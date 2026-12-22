"""kisscrit.deep: planning, timing, running and exporting large census runs (Tammes/kissing, packing, designs).

Status: untrusted (exploration or tooling; no part of the proof).

A *campaign* is a list of *jobs*; a job is cut into *shards* (a fixed number of random starts each).  A shard is a
pure function of (campaign seed, job id, shard index, job parameters), so a run gives the same files whatever the
core count, the order, or the machine (docs/deep-runs.md).  Everything computed is numerical (double precision).
"""
