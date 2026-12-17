"""Local Linux experiment lifecycle. Never signal a group without run ownership evidence."""
import os, re, json, signal, shutil, time, uuid, fcntl
from pathlib import Path
from contextlib import contextmanager
from datetime import datetime, timezone

ID = re.compile(r'\d{8}-\d{6}-[0-9a-f]{8}')

def read(p):
    try: return json.loads(p.read_text())
    except (OSError, ValueError): return {}

def runs(root):
    return sorted((p for p in root.iterdir() if ID.fullmatch(p.name) and not p.is_symlink() and p.is_dir() and (p/'request.json').is_file()), reverse=True)

@contextmanager
def lock(root):
    with (root/'.management.lock').open('a') as f:
        fcntl.flock(f, fcntl.LOCK_EX)
        yield

def processes():
    for p in Path('/proc').iterdir():
        if not p.name.isdigit(): continue
        try:
            fields=(p/'stat').read_text().rsplit(')',1)[1].split()
            if fields[0] in ('Z','X'): continue
            yield int(p.name), int(fields[2]), int(fields[3]), (p/'cmdline').read_bytes()
        except (OSError, ValueError, IndexError): continue

def activity(run):
    """Return active, owned groups. Unknown live groups block deletion, not signal."""
    try: pid=int((run/'pid').read_text())
    except (OSError, ValueError): pid=None
    needle=os.fsencode(str(run.resolve()))
    rows=list(processes())
    matching=[r for r in rows if needle in r[3]]
    groups={r[1] for r in matching if pid and r[1]==pid and r[2]==pid}
    live=bool(matching or (pid and any(r[1]==pid and r[2]==pid for r in rows)))
    return live, groups

def state_alive(run): return activity(run)[0]

def write_status(run, status):
    tmp=run/('.status-'+uuid.uuid4().hex+'.tmp')
    tmp.write_text(json.dumps(status,indent=2)); tmp.replace(run/'status.json')

def reconcile(run):
    s=read(run/'status.json')
    if s.get('state','STARTING') in ('RUNNING','STARTING','STOPPING') and not state_alive(run):
        now=datetime.now(timezone.utc).isoformat()
        s.update(run_id=run.name,state='STOPPED',ended=now,stop_reason='Worker no longer running; analysis did not record completion.')
        for stage in s.get('stages',{}).values():
            if stage.get('status')=='RUNNING': stage.update(status='STOPPED',detail='Analysis interrupted before stage completion.',updated=now)
            elif stage.get('status')=='PENDING': stage.update(status='SKIPPED',detail='Not executed after interruption.',updated=now)
        write_status(run,s)
    return s

def stop(root, run):
    with lock(root):
        if run not in runs(root): raise ValueError('Invalid experiment.')
        live, groups=activity(run)
        if live and not groups: raise ValueError('Cannot verify ownership of active processes; no signal sent.')
        for group in groups:
            if group<=1 or group==os.getpgrp(): raise ValueError('Unsafe process group.')
            try: os.killpg(group,signal.SIGTERM)
            except ProcessLookupError: pass
        for _ in range(20):
            if not state_alive(run): break
            time.sleep(.25)
        if state_alive(run): return False
        reconcile(run); return True

def delete(root, targets):
    with lock(root):
        existing=runs(root); targets=set(targets)
        if not targets or not targets.issubset(existing): raise ValueError('Experiment list changed; select again.')
        # Never delete while any worker is active, including possible input dependencies.
        if any(state_alive(p) for p in existing): raise ValueError('Stop all active analyses before deleting results.')
        for p in existing:
            if p in targets: continue
            req=read(p/'request.json')
            for key in ('input','metadata','genome','reused_cellranger_matrix'):
                value=req.get(key)
                if value and any(Path(value).resolve().is_relative_to(t.resolve()) for t in targets):
                    raise ValueError('A retained experiment depends on a selected result directory.')
        for p in targets:
            if p.is_symlink() or p.resolve().parent!=root.resolve(): raise ValueError('Unsafe directory.')
        recovery=root/'.removed_experiments'
        recovery.mkdir(exist_ok=True)
        if recovery.is_symlink() or recovery.resolve().parent!=root.resolve(): raise ValueError('Unsafe recovery folder.')
        for p in sorted(targets):
            dest=recovery/p.name
            if dest.exists(): raise ValueError('Recovery folder already contains '+p.name)
        for p in sorted(targets): p.rename(recovery/p.name)
