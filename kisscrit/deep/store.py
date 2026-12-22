"""Files of a run home: campaign, shards, state, result.  Atomic writes; nothing is ever edited in place.

Status: untrusted (exploration or tooling; no part of the proof).

<home>/campaign.json            the campaign as run (written once; a resume must match it)
<home>/shards/<job>/sNNNNNN.json  one finished shard (absent = not done); written to a temp name and renamed
<home>/state/STOP               its existence asks the runner to stop after the running shards
<home>/state/runner.json        the runner's last status (pid, start, cores, done/total)
<home>/logs/                    one log per worker process
<home>/result/                  merged census files and the manifest (the only files meant to leave the machine)
"""
import json
import os
import tempfile
from pathlib import Path


def atomic_write_json(obj, path):
    """Write JSON (UTF-8, LF, sorted keys, so equal content gives equal bytes) to a temp name, then rename."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(dir=str(path.parent), prefix='.tmp-', suffix='.json')
    try:
        with os.fdopen(fd, 'w', encoding='utf-8', newline='\n') as f:
            json.dump(obj, f, sort_keys=True, separators=(',', ':'))
            f.flush()
            os.fsync(f.fileno())
        os.replace(tmp, str(path))
    except BaseException:
        if os.path.exists(tmp):
            os.unlink(tmp)
        raise


def shard_path(home, job_id, shard):
    return Path(home) / 'shards' / job_id / ('s%06d.json' % shard)


def done_shards(home, job_id):
    """Set of finished shard indices of a job (a file that does not parse is not counted)."""
    d = Path(home) / 'shards' / job_id
    out = set()
    if d.is_dir():
        for p in d.glob('s*.json'):
            try:
                json.loads(p.read_text(encoding='utf-8'))
                out.add(int(p.stem[1:]))
            except (ValueError, OSError):
                pass
    return out


def load_campaign(path):
    from .jobs import validate
    c = json.loads(Path(path).read_text(encoding='utf-8'))
    ids = [j['id'] for j in c['jobs']]
    if len(set(ids)) != len(ids):
        raise ValueError('duplicate job ids')
    for j in c['jobs']:
        validate(j)
    c.setdefault('seed', 20261222)
    return c


def init_home(home, campaign):
    """Create the run home, or check that an existing one holds the same campaign (jobs and seed)."""
    home = Path(home)
    p = home / 'campaign.json'
    if p.exists():
        old = json.loads(p.read_text(encoding='utf-8'))
        if old['jobs'] != campaign['jobs'] or old['seed'] != campaign['seed']:
            raise SystemExit('%s holds a different campaign; use a new run home' % home)
    else:
        atomic_write_json(campaign, p)
    for sub in ('shards', 'state', 'logs', 'result'):
        (home / sub).mkdir(parents=True, exist_ok=True)
