"""Job kinds: what one shard of random starts does, and how shard results are keyed and merged.

Status: untrusted (exploration or tooling; no part of the proof).

A job is a dict {id, kind, params, starts, shard_starts}.  Kinds:

  kissing   params {N, d}                    random ascent of the min-distance function on S^{d-1} (kisscrit.search)
  packing   params {container, n, kkt}       balls in a container (kisscrit.packing); `kkt` = extra KKT-sampling
                                             starts per shard (0 = ascents only, the default)
  design    params {N, t, groups}            symmetric-stratum search for a spherical t-design on S^2; needs the
                                             critconfig checkout (contrib/designs) named by $CRITCONFIG_PATH

run_shard(job, shard, base_seed) returns a JSON-ready dict: `types` (records keyed as the census keys them), the
per-start timing and the count of starts.  Merge keeps one record per key (the one from the lowest shard index)
and sums the hits, so merging does not depend on the order of the shard files.
"""
import json
import os
import sys
import time

import numpy as np

from .seeds import shard_rng

KINDS = ('kissing', 'packing', 'design')


def container(name):
    """The container of a packing job, by the names of scripts/pack_maxima.py: sq, cube, tor, hex, disk, ball, tor3."""
    from ..packing import Ball, Cube, Torus
    if name == 'sq':
        return Cube(2)
    if name == 'cube':
        return Cube(3)
    if name == 'tor':
        return Torus(np.eye(2))
    if name == 'hex':
        return Torus([[1, 0], [0.5, 3 ** 0.5 / 2]])
    if name == 'tor3':
        return Torus(np.eye(3))
    if name == 'disk':
        return Ball(2)
    if name == 'ball':
        return Ball(3)
    raise ValueError('unknown container %r' % name)


def validate(job):
    """Raise ValueError unless the job dict is well formed; return it."""
    for k in ('id', 'kind', 'params', 'starts', 'shard_starts'):
        if k not in job:
            raise ValueError('job lacks %r' % k)
    if job['kind'] not in KINDS:
        raise ValueError('unknown kind %r' % job['kind'])
    if job['starts'] < 1 or job['shard_starts'] < 1:
        raise ValueError('starts and shard_starts must be positive')
    p = job['params']
    need = {'kissing': ('N', 'd'), 'packing': ('container', 'n'), 'design': ('N', 't')}[job['kind']]
    for k in need:
        if k not in p:
            raise ValueError('job %s: params lack %r' % (job['id'], k))
    if job['kind'] == 'packing':
        container(p['container'])
    return job


def n_shards(job):
    """Number of shards: ceil(starts / shard_starts); the last one may be shorter."""
    return -(-job['starts'] // job['shard_starts'])


def shard_size(job, shard):
    """Starts in shard `shard` (the last shard takes the remainder)."""
    return min(job['shard_starts'], job['starts'] - shard * job['shard_starts'])


def _kissing(job, rng, k):
    from ..ascent import ascend
    from ..geometry import random_config
    from ..search import Census, polish
    N, d = job['params']['N'], job['params']['d']
    C = Census(N, d)
    times = []
    for _ in range(k):
        t0 = time.perf_counter()
        X, _info = ascend(random_config(N, d, rng), maxit=job['params'].get('maxit', 5000))
        Xs, _ch = polish(X)
        if Xs is not None:
            C.add(Xs, 'ascent')
        times.append(time.perf_counter() - t0)
    return C.types, times


def _packing(job, rng, k):
    from ..packing import PCensus, active, ascend, kkt_check, kkt_solve
    cont = container(job['params']['container'])
    n = job['params']['n']
    C = PCensus(cont, n)
    times = []
    for _ in range(k):
        t0 = time.perf_counter()
        X, _r = ascend(cont, cont.random(n, rng))
        for tol in (1e-9, 1e-7, 1e-5):
            A, _t = active(cont, X, tol)
            Xs, t2, s, nf = kkt_solve(cont, X, A)
            if kkt_check(cont, Xs, t2, s, A, nf):
                C.add(cont.wrap(Xs), 'ascent')
                break
        times.append(time.perf_counter() - t0)
    extra = int(job['params'].get('kkt', 0))
    if extra:
        from ..packing import explore
        t0 = time.perf_counter()
        E = explore(cont, n, rng, ascents=0, kkt_starts=extra)
        for key, rec in E.types.items():
            if key in C.types:
                C.types[key]['hits'] += rec['hits']
            else:
                C.types[key] = rec
        times.append(time.perf_counter() - t0)
    return C.types, times


def _design(job, rng, k):
    path = os.environ.get('CRITCONFIG_PATH')
    if not path:
        raise RuntimeError('design jobs need $CRITCONFIG_PATH (a critconfig checkout)')
    sys.path.insert(0, os.path.join(path, 'contrib', 'designs'))
    import sphdesign
    p = job['params']
    seed = int(rng.integers(2 ** 31))
    t0 = time.perf_counter()
    sols = sphdesign.search_design(p['N'], p['t'], nstart=k, seed=seed, want=p.get('want', 3),
                                   **({'groups': p['groups']} if 'groups' in p else {}))
    dt = time.perf_counter() - t0
    types = {}
    for sol in (sols or []):
        rec = {k: (np.asarray(v).tolist() if isinstance(v, np.ndarray) else v) for k, v in sol.items()}
        key = json.dumps(rec.get('signature'), sort_keys=True, default=str)
        rec['signature'] = json.loads(key)
        rec['hits'] = 1
        types[key] = rec
    return types, [dt / max(k, 1)] * k


RUNNERS = {'kissing': _kissing, 'packing': _packing, 'design': _design}


def run_shard(job, shard, base_seed, starts=None):
    """Run shard `shard` of `job`; return {job, shard, starts, seed, types, seconds, ...}.  Deterministic in
    (base_seed, job id, shard, job parameters); `starts` overrides the shard size (the timing sample); `seconds` is the only machine-dependent field."""
    validate(job)
    k = starts if starts is not None else shard_size(job, shard)
    if k < 1:
        raise ValueError('shard %d is past the end of job %s' % (shard, job['id']))
    rng = shard_rng(base_seed, job['id'], shard)
    t0 = time.perf_counter()
    types, times = RUNNERS[job['kind']](job, rng, k)
    wall = time.perf_counter() - t0
    return dict(job=job['id'], kind=job['kind'], params=job['params'], shard=shard, starts=k, base_seed=base_seed,
                types=types, seconds=wall, start_seconds=[round(t, 6) for t in times])
