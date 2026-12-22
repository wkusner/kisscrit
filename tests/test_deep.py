"""Tests of kisscrit.deep (seed rule, shards, runner, timing, export).  Small jobs only: N = 3 on S^2 and the
4-point square packing.  Status: untrusted tooling."""
import json
import os
import subprocess
import sys

import numpy as np
import pytest

from kisscrit.deep import jobs as J
from kisscrit.deep import merge, runner, seeds, store, timing
from kisscrit.deep.cli import main as cli

ENV = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')


def tiny_campaign(path, seed=7):
    camp = dict(name='t', seed=seed, jobs=[
        dict(id='kissing-d3-n03', kind='kissing', params=dict(N=3, d=3), starts=4, shard_starts=2),
        dict(id='kissing-d3-n04', kind='kissing', params=dict(N=4, d=3), starts=2, shard_starts=1)])
    store.atomic_write_json(camp, path)
    return camp


def test_seed_rule_is_stable_and_independent():
    a = seeds.shard_rng(5, 'x', 3).random(4)
    b = seeds.shard_rng(5, 'x', 3).random(4)
    assert np.array_equal(a, b)
    assert not np.array_equal(a, seeds.shard_rng(5, 'x', 4).random(4))
    assert not np.array_equal(a, seeds.shard_rng(5, 'y', 3).random(4))
    assert seeds.job_hash('kissing-d3-n03') == seeds.job_hash('kissing-d3-n03')


def test_validate_and_sizes():
    j = dict(id='a', kind='kissing', params=dict(N=3, d=3), starts=5, shard_starts=2)
    assert J.n_shards(j) == 3 and [J.shard_size(j, s) for s in range(3)] == [2, 2, 1]
    with pytest.raises(ValueError):
        J.validate(dict(j, kind='nope'))
    with pytest.raises(ValueError):
        J.validate(dict(j, params=dict(N=3)))
    with pytest.raises(ValueError):
        J.validate(dict(id='p', kind='packing', params=dict(container='zz', n=4), starts=1, shard_starts=1))


def test_shard_is_deterministic():
    j = dict(id='kissing-d3-n03', kind='kissing', params=dict(N=3, d=3), starts=4, shard_starts=2)
    a, b = J.run_shard(j, 1, 11), J.run_shard(j, 1, 11)
    assert a['types'] == b['types'] and a['starts'] == 2
    assert J.run_shard(j, 0, 11)['starts'] == 2


def test_check_cores():
    n = os.cpu_count() or 1
    assert runner.check_cores(1) == 1
    with pytest.raises(SystemExit):
        runner.check_cores(n + 1)
    with pytest.raises(SystemExit):
        runner.check_cores(n, reserve=1)
    with pytest.raises(SystemExit):
        runner.check_cores(0)


def test_run_resume_and_export_are_order_independent(tmp_path):
    cp = tmp_path / 'c.json'
    camp = tiny_campaign(cp)
    h1, h2 = tmp_path / 'h1', tmp_path / 'h2'
    # run 1: two workers, stopped at once by the STOP file after the first call? no: run to the end
    assert runner.run(h1, cp, cores=2, nice=0, poll=0.05) == 4
    assert runner.progress(h1, camp) == (4, 4)
    assert runner.run(h1, cp, cores=2, nice=0, poll=0.05) == 0          # resume does nothing
    # run 2: one worker, shards in reverse order by running them by hand
    store.init_home(h2, camp)
    for job in reversed(camp['jobs']):
        for s in reversed(range(J.n_shards(job))):
            subprocess.run([sys.executable, '-m', 'kisscrit.deep.worker', str(h2), job['id'], str(s)], check=True, env=ENV)
    m1, m2 = merge.export(h1), merge.export(h2)
    for jid in ('kissing-d3-n03', 'kissing-d3-n04'):
        b1 = (h1 / 'result' / 'census' / (jid + '.json')).read_bytes()
        b2 = (h2 / 'result' / 'census' / (jid + '.json')).read_bytes()
        assert b1 == b2                                              # byte-identical whatever the order or cores
        assert m1['jobs'][jid]['shard_sha256'] == m2['jobs'][jid]['shard_sha256']
    d = json.loads((h1 / 'result' / 'census' / 'kissing-d3-n03.json').read_text())
    assert d['N'] == 3 and d['d'] == 3 and d['types']                # the census_n*.json layout
    from kisscrit.search import Census
    assert Census.load(str(h1 / 'result' / 'census' / 'kissing-d3-n03.json')).types
    assert 'host' not in m1 and m1['seed'] == 7 and m1['commit'] != 'x'
    assert (h1 / 'result' / 'summary.txt').read_text().startswith('numerical')


def test_stop_file_and_other_campaign_refused(tmp_path):
    cp = tmp_path / 'c.json'
    camp = tiny_campaign(cp)
    home = tmp_path / 'h'
    store.init_home(home, camp)
    (home / 'state').mkdir(exist_ok=True)
    (home / 'state' / 'STOP').write_text('stop')
    assert runner.run(home, cp, cores=1, nice=0, poll=0.05) == 0     # stopped before starting anything
    other = dict(camp, seed=8)
    with pytest.raises(SystemExit):
        store.init_home(home, other)


def test_timing_projection():
    j = dict(id='kissing-d3-n03', kind='kissing', params=dict(N=3, d=3), starts=1000, shard_starts=10)
    m = timing.measure(j, 3, 1)
    assert m['seconds_per_start']['mean'] > 0 and m['types'] >= 1
    p = timing.project(m, 3600, 4)
    assert abs(p['cpu_hours'] - 3600 * m['seconds_per_start']['mean'] / 3600) < 1e-9
    assert abs(p['wall_hours'] - p['cpu_hours'] / 4) < 1e-12
    assert timing.chao1([1, 1, 2, 5])[:3] == (4, 2, 1)


def test_packing_shard_and_cli_preset(tmp_path):
    j = dict(id='pack-sq-n04', kind='packing', params=dict(container='sq', n=4, kkt=0), starts=2, shard_starts=2)
    r = J.run_shard(j, 0, 3)
    assert r['starts'] == 2 and r['types']
    out = tmp_path / 'm.json'
    cli(['campaign', '--preset', 'measure-j2', '--out', str(out)])
    c = store.load_campaign(out)
    assert [x['params']['N'] for x in c['jobs']] == list(range(9, 15))
    for name in ('measure-j5', 'grid-j2-s2', 'grid-j2-s3', 'grid-j5', 'designs'):
        cli(['campaign', '--preset', name, '--out', str(tmp_path / (name + '.json'))])
        store.load_campaign(tmp_path / (name + '.json'))


def test_design_kind_needs_critconfig_or_runs(monkeypatch):
    j = dict(id='d', kind='design', params=dict(N=6, t=3), starts=2, shard_starts=2)
    if os.environ.get('CRITCONFIG_PATH'):
        r = J.run_shard(j, 0, 1)
        json.dumps(r)
        assert r['starts'] == 2
    else:
        with pytest.raises(RuntimeError):
            J.run_shard(j, 0, 1)
