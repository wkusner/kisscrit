"""The job runner: a pool of worker processes sized to a core budget.

Status: untrusted (exploration or tooling; no part of the proof).

The runner takes the shards that are not done, in the order of the campaign's jobs (earlier jobs first, so a
campaign lists its protected jobs first), and keeps at most `cores` worker processes alive.  Workers are launched
with an argument list (no shell), at the given nice level, one thread each.  The core budget is a number the
caller sets (`--cores`); it is refused if it exceeds the machine's CPU count, and `--reserve` leaves cores free
(the default reserve is 0).  Stopping: create <home>/state/STOP, send SIGINT/SIGTERM to the runner, or let the
wall-clock `--hours` budget end; running shards finish (they are short), nothing new starts.
"""
import json
import os
import signal
import subprocess
import sys
import time
from pathlib import Path

from .jobs import n_shards
from .store import atomic_write_json, done_shards, init_home, load_campaign


def pending(home, campaign):
    """List of (job_id, shard) not yet done, campaign order, shard order."""
    out = []
    for j in campaign['jobs']:
        have = done_shards(home, j['id'])
        out += [(j['id'], s) for s in range(n_shards(j)) if s not in have]
    return out


def progress(home, campaign):
    """(done, total) shard counts over the campaign."""
    tot = sum(n_shards(j) for j in campaign['jobs'])
    return tot - len(pending(home, campaign)), tot


def check_cores(cores, reserve=0, nproc=None):
    """Validate a core budget: 1 <= cores and cores + reserve <= CPU count.  Returns the number to use."""
    nproc = nproc or os.cpu_count() or 1
    if cores < 1:
        raise SystemExit('--cores must be at least 1')
    if cores + reserve > nproc:
        raise SystemExit('--cores %d plus --reserve %d exceeds the %d CPUs of this machine' % (cores, reserve, nproc))
    return cores


def run(home, campaign_path, cores, nice=19, hours=None, reserve=0, poll=0.5, python=None, log=print):
    """Run the campaign's missing shards with at most `cores` workers.  Returns the number of shards finished by
    this call.  Safe to call again: finished shards are skipped."""
    camp = load_campaign(campaign_path)
    cores = check_cores(cores, reserve)
    init_home(home, camp)
    home = Path(home)
    stop_file = home / 'state' / 'STOP'
    deadline = time.time() + hours * 3600 if hours else None
    todo = pending(home, camp)
    python = python or sys.executable
    stopping = []

    def _stop(*_):
        stopping.append(1)
    old = [signal.signal(s, _stop) for s in (signal.SIGINT, signal.SIGTERM)]
    t_start = time.time()
    running = {}   # Popen -> (job, shard)
    finished = 0
    total = len(todo) + progress(home, camp)[0]

    def status(state):
        atomic_write_json(dict(state=state, pid=os.getpid(), cores=cores, nice=nice, started=t_start,
                               updated=time.time(), done=progress(home, camp)[0], total=total),
                          home / 'state' / 'runner.json')
    try:
        while todo or running:
            halt = bool(stopping) or stop_file.exists() or (deadline is not None and time.time() > deadline)
            while todo and len(running) < cores and not halt:
                job_id, s = todo.pop(0)
                lp = open(home / 'logs' / ('%s-s%06d.log' % (job_id, s)), 'ab')
                cmd = [python, '-m', 'kisscrit.deep.worker', str(home), job_id, str(s)]
                env = dict(os.environ)
                env.update({v: '1' for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS')})
                kw = {'preexec_fn': (lambda: os.nice(nice))} if hasattr(os, 'nice') and nice else {}
                running[subprocess.Popen(cmd, stdout=lp, stderr=lp, env=env, **kw)] = (job_id, s)
            for p in list(running):
                rc = p.poll()
                if rc is not None:
                    job_id, s = running.pop(p)
                    if rc != 0:
                        log('worker for %s shard %d exited with %d (see logs/)' % (job_id, s, rc))
                    else:
                        finished += 1
            status('stopping' if halt else 'running')
            if halt and not running:
                break
            time.sleep(poll)
        status('finished' if not todo else 'stopped')
    finally:
        for s, h in zip((signal.SIGINT, signal.SIGTERM), old):
            signal.signal(s, h)
        if stop_file.exists() and not todo:
            stop_file.unlink()
    return finished


def status_text(home):
    """One-paragraph status of a run home (what the runner last wrote and the shard counts)."""
    home = Path(home)
    camp = load_campaign(home / 'campaign.json')
    done, tot = progress(home, camp)
    lines = ['shards %d of %d done' % (done, tot)]
    for j in camp['jobs']:
        lines.append('  %-28s %d / %d' % (j['id'], len(done_shards(home, j['id'])), n_shards(j)))
    rp = home / 'state' / 'runner.json'
    if rp.exists():
        r = json.loads(rp.read_text(encoding='utf-8'))
        lines.append('runner: %s, %d cores, nice %d, updated %s' % (
            r['state'], r['cores'], r['nice'], time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime(r['updated']))))
    return '\n'.join(lines)
