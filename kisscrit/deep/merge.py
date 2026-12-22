"""Merge shards into census files and the manifest; write atlas-ready exports.

Status: untrusted (exploration or tooling; no part of the proof).

Merging reads the shard files of a job in shard order and keeps, for each type key, the record of the lowest shard
index, with `hits` summed over all shards.  The result does not depend on the order in which shards were
finished.  Exports (under <home>/result/):

  census/<job id>.json     kissing: {N, d, types}, the format of results/census_n*.json (Census.load reads it,
                           the atlas importer importers/kissing.py reads it at a pinned commit);
                           packing: {container, n, types}, the format of PCensus.dump; design: {N, t, types}.
  summary.txt              per job: starts done, types, best value, hits of the best, discovery estimate,
                           and, for kissing d = 3, the Euler line against chi(M_{0,N}) when the smaller N are
                           in the same campaign
  manifest.json            commit, seed, versions, campaign hash, shard hashes, totals, UTC time; no host name,
                           user or path.  Hostname goes in only if --host is given (the plan names w227-2).
  timing.json              seconds per start by job, from the shards
"""
import hashlib
import json
import platform
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from .jobs import n_shards
from .store import atomic_write_json, done_shards, load_campaign, shard_path
from .timing import chao1


def _git_commit(repo):
    import subprocess
    try:
        return subprocess.run(['git', '-C', str(repo), 'rev-parse', 'HEAD'], capture_output=True, check=True,
                              text=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return None


def merge_job(home, job):
    """Merged {key: record} of one job, the shard hashes, and (starts done, seconds, per-start seconds)."""
    types, hashes, starts, secs = {}, {}, 0, []
    for s in sorted(done_shards(home, job['id'])):
        raw = Path(shard_path(home, job['id'], s)).read_bytes()
        sh = json.loads(raw.decode('utf-8'))
        # the hash covers what is machine independent (the types), not the timings
        hashes[s] = hashlib.sha256(json.dumps(sh['types'], sort_keys=True, separators=(',', ':')).encode()).hexdigest()
        starts += sh['starts']
        secs += sh['start_seconds']
        for k, rec in sh['types'].items():
            if k in types:
                types[k]['hits'] += rec['hits']
            else:
                rec = dict(rec)
                rec['first_shard'] = s
                types[k] = rec
    return types, hashes, starts, secs


def _ordered(job, types):
    key = {'kissing': lambda t: (-t['r'], t.get('coindex', 0)),
           'packing': lambda t: (-t['rho'], t.get('coindex', 0))}.get(job['kind'], lambda t: (0, 0))
    return sorted(types.items(), key=lambda kv: key(kv[1]) + (kv[0],))


def census_payload(job, types):
    """The export payload of a job (see the module doc for the three formats)."""
    recs = [dict(v) for _k, v in _ordered(job, types)]
    p = job['params']
    if job['kind'] == 'kissing':
        return dict(N=p['N'], d=p['d'], types=recs)
    if job['kind'] == 'packing':
        return dict(container=job['params']['container'], n=p['n'], types=recs)
    return dict(N=p['N'], t=p['t'], types=recs)


def euler_lines(campaign, merged):
    """For d = 3 kissing jobs: signed count against chi(M_{0,N}), using the campaign's own smaller-N censuses."""
    from ..search import Census, chi_M0N, euler_check
    by_n = {}
    for j in campaign['jobs']:
        if j['kind'] == 'kissing' and j['params']['d'] == 3 and j['id'] in merged:
            C = Census(j['params']['N'], 3)
            C.types = merged[j['id']]
            by_n[j['params']['N']] = C
    out = {}
    for N in sorted(by_n):
        sub = {n: c for n, c in by_n.items() if n <= N}
        if len(sub) < N - 2:        # the sum needs every n from 3 to N
            continue
        try:
            tot, skipped = euler_check(sub, N)
            out[N] = dict(signed_count=tot, chi=chi_M0N(N), skipped=len(skipped))
        except Exception as e:     # a type without a field the check needs
            out[N] = dict(error=str(e))
    return out


def export(home, host=None):
    """Merge every job and write result/. Returns the manifest dict."""
    home = Path(home)
    camp = load_campaign(home / 'campaign.json')
    res = home / 'result'
    (res / 'census').mkdir(parents=True, exist_ok=True)
    merged, manifest_jobs, lines, timing = {}, {}, [], {}
    for job in camp['jobs']:
        types, hashes, starts, secs = merge_job(home, job)
        merged[job['id']] = types
        atomic_write_json(census_payload(job, types), res / 'census' / ('%s.json' % job['id']))
        hits = [t['hits'] for t in types.values()]
        obs, f1, f2, est = chao1(hits)
        ordered = _ordered(job, types)
        best = ordered[0][1] if ordered else None
        val = (best.get('r') if job['kind'] == 'kissing' else best.get('rho')) if best else None
        lines.append('%-26s starts %8d/%-8d shards %d/%d  types %5d  best %s  hits(best) %s  f1 %d f2 %d  chao1 %.1f'
                     % (job['id'], starts, job['starts'], len(hashes), n_shards(job), obs,
                        ('%.12f' % val) if val is not None else '-', best['hits'] if best else '-', f1, f2, est))
        manifest_jobs[job['id']] = dict(params=job['params'], kind=job['kind'], starts_done=starts,
                                        starts_planned=job['starts'], shards=len(hashes), types=obs,
                                        shard_sha256=hashes)
        if secs:
            timing[job['id']] = dict(starts=len(secs), mean=float(np.mean(secs)), median=float(np.median(secs)),
                                     p90=float(np.percentile(secs, 90)), cpu_hours=float(np.sum(secs) / 3600))
    eu = euler_lines(camp, merged)
    for N, e in eu.items():
        lines.append('Euler N=%d: %s' % (N, e))
    header = ('numerical (double precision); nothing here is verified; "found" never means "all": a census from random '
              'starts is complete only if an independent check says so (the Euler line is one such check)')
    (res / 'summary.txt').write_text(header + '\n' + '\n'.join(lines) + '\n', encoding='utf-8', newline='\n')
    atomic_write_json(timing, res / 'timing.json')
    import numpy
    import scipy
    manifest = dict(
        label=header, written_utc=datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'),
        commit=_git_commit(Path(__file__).resolve().parents[2]), seed=camp['seed'],
        campaign_sha256=hashlib.sha256((home / 'campaign.json').read_bytes()).hexdigest(),
        versions=dict(python=platform.python_version(), numpy=numpy.__version__, scipy=scipy.__version__),
        jobs=manifest_jobs, euler=eu)
    if host:
        manifest['host'] = host
    atomic_write_json(manifest, res / 'manifest.json')
    return manifest
