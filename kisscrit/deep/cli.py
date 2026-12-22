"""Command line: python -m kisscrit.deep {campaign,time,run,status,stop,export}.

Status: untrusted (exploration or tooling; no part of the proof).

  campaign  write a campaign file (a grid of jobs) or a preset from the packing plan
  time      run the timing harness on a campaign and print the projection for a core budget
  run       run the missing shards with at most --cores workers (resumable)
  status    shard counts and the runner's last state
  stop      ask a running runner to stop after its current shards
  export    merge shards into result/ (census files, summary, manifest, timing)
"""
import argparse
import json
import sys
from pathlib import Path

from . import presets
from .store import atomic_write_json, init_home, load_campaign


def parse_range(s):
    out = []
    for part in str(s).split(','):
        a, _, b = part.partition('-')
        out += list(range(int(a), int(b or a) + 1))
    return out


def cmd_campaign(a):
    if a.preset:
        camp = presets.PRESETS[a.preset](a.seed)
    else:
        jobs = []
        for n in parse_range(a.N):
            if a.kind == 'kissing':
                jobs.append(presets.kissing_job(n, a.d, a.starts, a.shard_starts))
            elif a.kind == 'packing':
                jobs.append(presets.packing_job(a.container, n, a.starts, a.shard_starts, a.kkt))
            else:
                raise SystemExit('use a preset for design jobs')
        camp = dict(name=a.name or 'custom', seed=a.seed, jobs=jobs)
    atomic_write_json(camp, a.out)
    print('wrote %s: %d jobs, %d starts' % (a.out, len(camp['jobs']), sum(j['starts'] for j in camp['jobs'])))


def cmd_time(a):
    from .runner import check_cores
    from .timing import measure, project
    camp = load_campaign(a.campaign)
    cores = check_cores(a.cores)
    rows, tot_cpu = [], 0.0
    for job in camp['jobs']:
        m = measure(job, a.sample, camp['seed'])
        pr = project(m, job['starts'], cores)
        rows.append(dict(measure=m, projection=pr))
        tot_cpu += pr['cpu_hours']
        print('%-26s %.3f s/start (p90 %.3f)  types %d (f1 %d f2 %d, chao1 %.1f)  %d starts: %.2f CPU-h, %.2f h wall on %d cores'
              % (job['id'], m['seconds_per_start']['mean'], m['seconds_per_start']['p90'], m['types'], m['f1'], m['f2'],
                 m['chao1_total'], job['starts'], pr['cpu_hours'], pr['wall_hours'], cores), flush=True)
    print('total %.2f CPU-h, %.2f h wall on %d cores (perfect scaling; a lower bound)' % (tot_cpu, tot_cpu / cores, cores))
    if a.out:
        atomic_write_json(dict(sample=a.sample, cores=cores, rows=rows, total_cpu_hours=tot_cpu), a.out)


def cmd_run(a):
    from .runner import run
    n = run(a.home, a.campaign, a.cores, nice=a.nice, hours=a.hours, reserve=a.reserve)
    print('finished %d shards in this call' % n)


def cmd_status(a):
    from .runner import status_text
    print(status_text(a.home))


def cmd_stop(a):
    p = Path(a.home) / 'state' / 'STOP'
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text('stop\n', encoding='utf-8')
    print('asked the runner to stop (removed on the next run)')


def cmd_export(a):
    from .merge import export
    m = export(a.home, a.host)
    print(json.dumps({k: v['types'] for k, v in m['jobs'].items()}))
    print('wrote %s' % (Path(a.home) / 'result'))


def main(argv=None):
    ap = argparse.ArgumentParser(prog='python -m kisscrit.deep', description=__doc__.split('\n\n')[0])
    sub = ap.add_subparsers(dest='cmd', required=True)
    c = sub.add_parser('campaign')
    c.add_argument('--preset', choices=sorted(presets.PRESETS))
    c.add_argument('--kind', choices=('kissing', 'packing'), default='kissing')
    c.add_argument('--N', default='9-14')
    c.add_argument('--d', type=int, default=3)
    c.add_argument('--container', default='sq')
    c.add_argument('--starts', type=int, default=1000)
    c.add_argument('--shard-starts', type=int, default=50)
    c.add_argument('--kkt', type=int, default=0)
    c.add_argument('--seed', type=int, default=20261222)
    c.add_argument('--name')
    c.add_argument('--out', required=True)
    c.set_defaults(f=cmd_campaign)
    t = sub.add_parser('time')
    t.add_argument('campaign')
    t.add_argument('--sample', type=int, default=20)
    t.add_argument('--cores', type=int, default=1)
    t.add_argument('--out')
    t.set_defaults(f=cmd_time)
    r = sub.add_parser('run')
    r.add_argument('campaign')
    r.add_argument('--home', required=True)
    r.add_argument('--cores', type=int, required=True)
    r.add_argument('--reserve', type=int, default=0)
    r.add_argument('--nice', type=int, default=19)
    r.add_argument('--hours', type=float)
    r.set_defaults(f=cmd_run)
    for name, f in (('status', cmd_status), ('stop', cmd_stop)):
        s = sub.add_parser(name)
        s.add_argument('--home', required=True)
        s.set_defaults(f=f)
    e = sub.add_parser('export')
    e.add_argument('--home', required=True)
    e.add_argument('--host', help='host name to record in the manifest (omitted by default)')
    e.set_defaults(f=cmd_export)
    a = ap.parse_args(argv)
    a.f(a)


if __name__ == '__main__':
    main()
