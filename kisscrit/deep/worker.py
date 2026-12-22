"""One worker process: run one shard of one job and write it.  python -m kisscrit.deep.worker HOME JOB SHARD

Status: untrusted (exploration or tooling; no part of the proof).

Numerics are single-threaded (the BLAS variables are set before numpy is imported).  A shard that already exists is
left alone, so a restart never redoes finished work.
"""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ[_v] = '1'
import sys  # noqa: E402


def main(argv=None):
    from .jobs import run_shard
    from .store import atomic_write_json, load_campaign, shard_path
    home, job_id, shard = (argv or sys.argv[1:])[:3]
    shard = int(shard)
    camp = load_campaign(os.path.join(home, 'campaign.json'))
    job = next(j for j in camp['jobs'] if j['id'] == job_id)
    path = shard_path(home, job_id, shard)
    if path.exists():
        return 0
    atomic_write_json(run_shard(job, shard, camp['seed']), path)
    return 0


if __name__ == '__main__':
    sys.exit(main())
