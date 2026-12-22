# Deep runs: `kisscrit.deep`

Status: untrusted tooling.  Everything a run produces is numerical (double precision), level 0.  A census from random
starts says what was *found*, never that it is *all*; the Euler line in `summary.txt` is the one independent check
(sphere, d = 3).  This is the code for the plan `packing-plan-2026-12-22.md` (steps 1 to 5, jobs J2, J3, J5).  Nothing
here has been run on w227; the tests ran on a 4-core sandbox.

## Model

* A **campaign** (`campaign.json`: `name`, `seed`, `jobs`) is a list of jobs.  A **job** is `{id, kind, params, starts,
  shard_starts}`.  A **shard** is `shard_starts` random starts (the last may be shorter).
* Kinds: `kissing` (`N`, `d`: random ascent of the min-distance function on S^(d-1), `kisscrit.search`), `packing`
  (`container` in sq, cube, tor, hex, disk, ball, tor3; `n`; optional `kkt` extra KKT-sampling starts per shard),
  `design` (`N`, `t`: spherical t-design search on S^2 through critconfig's `contrib/designs/sphdesign.py`; needs
  `CRITCONFIG_PATH`).  Sticky spheres are **not** included: the script lives in commonplace and N = 9 (50 against 52) is
  unresolved (plan J4).
* **Seed rule.** Shard rng = `default_rng(SeedSequence([campaign seed, sha256(job id)[:8], shard index]))`.  A shard's
  types depend only on those and the job parameters, so the merged census files are byte-identical whatever the core
  count, order or machine (tested: two workers against shards run by hand in reverse order).  Only per-start seconds
  vary.
* **Files** (`<home>`): `campaign.json`, `shards/<job>/sNNNNNN.json` (atomic, absent = not done), `state/`, `logs/`,
  `result/` (the only part meant to leave the machine).  A resume with another campaign or seed is refused.
* **Core budget.** `--cores K` workers at most, each one process with BLAS threads set to 1 (threaded BLAS was 200
  times slower in the Gaussian sweep), at `--nice` (default 19).  K above the CPU count, or K plus `--reserve` above it,
  is refused.  Jobs run in campaign order, so list protected jobs first.  `--hours` stops launching new shards after
  a wall-clock budget; `stop` or SIGINT/SIGTERM does the same; running shards (short) finish.

## Commands

```
python -m kisscrit.deep campaign --preset measure-j2 --out m2.json          # or --kind/--N/--starts/...
python -m kisscrit.deep time m2.json --sample 20 --cores 32 --out timing.json
python -m kisscrit.deep run m2.json --home ~/deep/measure-j2 --cores 16 --hours 3
python -m kisscrit.deep status --home ~/deep/measure-j2
python -m kisscrit.deep stop   --home ~/deep/measure-j2
python -m kisscrit.deep export --home ~/deep/measure-j2 --host w227-2
```

Presets: `measure-j2`, `measure-j5` (plan step 3), `grid-j2-s2`, `grid-j2-s3`, `grid-j5`, `designs` (plan step 5; start
counts are placeholders for the plan's guesses, replace them from `time`).

## Timing harness

`time` runs `--sample` starts per job in one process (a shard index that no real shard uses) and prints seconds per
start (mean, median, p90), the distinct types seen, the singletons f1 and doubletons f2, the Chao1 estimate of the
total, and the projected CPU-hours and wall hours at `--cores` (perfect scaling, so a lower bound on wall time).  The
projection assumes starts cost what the sample did.  The Chao1 number is a lower bound under strong assumptions; read it
with f1 and f2.  `export` writes `timing.json` from the shards actually run.

**First measurement (4-core sandbox, single thread):** an N = 4 start on S^2 took about 4 s and a 4-ball square
packing start about 2.5 s.  That looks slow for such small cases (the sandbox is slow, and `ascend` runs up to 5000
iterations); measure on w227 before sizing anything, and treat a 100 000-start grid as unaffordable until then.

## Output

`result/census/<job>.json`: kissing `{N, d, types}` (the layout of `results/census_n*.json`; `importers/kissing.py` of
critconfig-atlas reads that layout from a pinned kisscrit commit, so a run's file is committed here and imported by
commit); packing `{container, n, types}` (the `PCensus.dump` layout); design `{N, t, types}`.  Each type has the
census's own fields, `hits` summed over shards and `first_shard`.  `summary.txt`, `timing.json` and `manifest.json`
(commit, seed, versions, campaign sha256, per-shard sha256 of the types; the host name only with `--host`).

Atlas side: kissing files need no new importer for d = 3.  Packing and design files have **no atlas importer yet**
(the atlas has `importers/kissing.py`, `capdisc.py`, `capengine.py`); that is the next piece.

## Launching on w227 (when Woden says go)

1. Ask first (commonplace AGENTS.md): core cap, quota, priority, GPU (open in `w227-priority-and-core-cap.md`); never
   touch the running `~/sphcap-env` job.
2. `git clone` kisscrit at the PR's commit; `pip install -e ".[test]"` in a venv; for designs also clone critconfig and
   export `CRITCONFIG_PATH`.  Run `pytest -q tests/test_deep.py` first.
3. In tmux: `time` (plan step 3: measure-j2 and measure-j5, under 20 CPU-h), then size a grid from `timing.json`, `run`
   with `--cores` at the agreed cap and `--nice 19`.
4. `export`, copy `result/` back by hand; no source of truth moves without his yes.

## Limits

* The kissing ascent and the packing ascent are the existing single-process Python code, unchanged.
* The `kissing` job has no surgery phase; `scripts/explore/` has one for N = 12.  Surgery is the next addition.
* `kkt` extra starts for packing run inside one shard and are not timed per start.
* No GPU path.  J1 (the twelve-sphere completeness run) is not part of this library: it has its own runbook.
