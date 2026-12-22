"""The seed rule of the deep runs.

Status: untrusted (exploration or tooling; no part of the proof).

rng(base, job_id, shard) = numpy.random.default_rng(SeedSequence([base, h(job_id), shard])), with h the first 8
bytes of sha256(job_id) read as an integer.  The job id is a text, so the stream does not depend on the order of
jobs in a campaign or on the number of workers.
"""
import hashlib

import numpy as np


def job_hash(job_id):
    """First 8 bytes of sha256 of the job id, as an integer (a stable, platform-independent mixing word)."""
    return int.from_bytes(hashlib.sha256(job_id.encode('utf-8')).digest()[:8], 'big')


def shard_rng(base, job_id, shard):
    """The generator of one shard: default_rng(SeedSequence([base, job_hash(job_id), shard]))."""
    return np.random.default_rng(np.random.SeedSequence([int(base), job_hash(job_id), int(shard)]))
