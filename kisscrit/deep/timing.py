"""The timing harness: measure the cost of a start and the rate of new types, then project a campaign.

Status: untrusted (exploration or tooling; no part of the proof).

For each job it runs `sample` single starts (one process, one thread, the job's own seed rule, shard index
SAMPLE_SHARD so the sample never collides with a real shard) and records the seconds per start (mean, median,
90th percentile, max), the number of distinct types and the discovery curve.  From the curve it gives a
Good-Turing / Chao1 estimate of how many types the sample has not seen (f1^2 / (2 f2), f1 = types seen once, f2 =
types seen twice), and the *projection*: CPU-hours = starts * mean seconds / 3600, wall hours = CPU-hours / cores.
The projection is a guess: it assumes starts cost what the sample's did and says nothing about completeness.  The
unseen-types estimate is a lower bound of the Chao type and is reported with f1 and f2 so the reader can judge it.
"""
import time

import numpy as np

from .jobs import run_shard, validate

SAMPLE_SHARD = 10 ** 6


def chao1(counts):
    """(observed, f1, f2, estimated_total) for a list of hit counts; Chao1 lower bound f1(f1-1)/(2(f2+1)) added."""
    obs = len(counts)
    f1 = sum(1 for c in counts if c == 1)
    f2 = sum(1 for c in counts if c == 2)
    return obs, f1, f2, obs + f1 * (f1 - 1) / (2.0 * (f2 + 1))


def measure(job, sample, base_seed):
    """Time `sample` starts of `job`.  Returns a dict (JSON-ready) with the statistics and the discovery curve."""
    validate(job)
    j = dict(job, starts=sample, shard_starts=sample)
    t0 = time.perf_counter()
    res = run_shard(j, SAMPLE_SHARD, base_seed, starts=sample)
    wall = time.perf_counter() - t0
    secs = np.array(res['start_seconds']) if res['start_seconds'] else np.array([wall / sample])
    hits = [t['hits'] for t in res['types'].values()]
    obs, f1, f2, est = chao1(hits)
    per = float(secs.sum() / sample)
    return dict(job=job['id'], kind=job['kind'], params=job['params'], sample=sample, wall_seconds=wall,
                seconds_per_start=dict(mean=per, median=float(np.median(secs)), p90=float(np.percentile(secs, 90)),
                                       max=float(secs.max())),
                types=obs, f1=f1, f2=f2, chao1_total=est, best_hits=max(hits) if hits else 0)


def project(m, starts, cores):
    """Projection of `starts` starts of a measured job on `cores` cores: CPU-hours and wall hours (perfect scaling)."""
    cpu_h = starts * m['seconds_per_start']['mean'] / 3600.0
    return dict(starts=starts, cpu_hours=cpu_h, wall_hours=cpu_h / cores, cores=cores)


def starts_for_hours(m, cpu_hours):
    """Number of starts that fit into `cpu_hours` CPU-hours at the measured mean cost."""
    return int(cpu_hours * 3600.0 / max(m['seconds_per_start']['mean'], 1e-9))
