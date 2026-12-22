"""Presets: the campaigns of the packing plan (atlas-w227/packing-plan-2026-12-22.md, section 3).

Status: untrusted (exploration or tooling; no part of the proof).

  measure-j2   step 3, S^2: rate and discovery curve at N = 9..14 (a sample, not a census)
  measure-j5   step 3, packing: square, disk, torus at N = 6..12
  grid-j2-s2   step 5, S^2: N = 9..24, 10^5 starts each (sizes to be set from the timing run)
  grid-j2-s3   step 5, S^3: N = 5..30, 10^5 starts each
  grid-j5      step 5, packing grid: sq, disk, tor, hex N = 11..30; cube, ball, tor3 N = 4..30
  designs      step 5, J3: the two missing strengths (N = 29, t = 6; N = 37, t = 7) and N = 9, t = 3

The preset start counts are placeholders for the plan's guesses; `kisscrit.deep time` gives the numbers to replace
them with.  Nothing here runs anything.
"""


def kissing_job(N, d, starts, shard_starts=100):
    return dict(id='kissing-d%d-n%02d' % (d, N), kind='kissing', params=dict(N=N, d=d), starts=starts,
                shard_starts=shard_starts)


def packing_job(container, n, starts, shard_starts=50, kkt=0):
    return dict(id='pack-%s-n%02d' % (container, n), kind='packing', params=dict(container=container, n=n, kkt=kkt),
                starts=starts, shard_starts=shard_starts)


def design_job(N, t, starts, shard_starts=200):
    return dict(id='design-n%02d-t%d' % (N, t), kind='design', params=dict(N=N, t=t), starts=starts,
                shard_starts=shard_starts)


def _c(name, seed, jobs):
    return dict(name=name, seed=seed, jobs=jobs)


PRESETS = {
    'measure-j2': lambda seed: _c('measure-j2', seed, [kissing_job(n, 3, 2000, 100) for n in range(9, 15)]),
    'measure-j5': lambda seed: _c('measure-j5', seed, [packing_job(c, n, 400, 50) for c in ('sq', 'disk', 'tor')
                                                       for n in range(6, 13)]),
    'grid-j2-s2': lambda seed: _c('grid-j2-s2', seed, [kissing_job(n, 3, 100000, 200) for n in range(9, 25)]),
    'grid-j2-s3': lambda seed: _c('grid-j2-s3', seed, [kissing_job(n, 4, 100000, 200) for n in range(5, 31)]),
    'grid-j5': lambda seed: _c('grid-j5', seed,
                               [packing_job(c, n, 20000, 50) for c in ('sq', 'disk', 'tor', 'hex') for n in range(11, 31)]
                               + [packing_job(c, n, 20000, 50) for c in ('cube', 'ball', 'tor3') for n in range(4, 31)]),
    'designs': lambda seed: _c('designs', seed, [design_job(29, 6, 20000), design_job(37, 7, 20000), design_job(9, 3, 20000)]),
}
