import json, subprocess, sys, time
from pathlib import Path
import pytest
from app.run_management import activity, reconcile, stop, delete, runs

def make(root, name='20261215-161120-cfcea130'):
    p=root/name;p.mkdir();(p/'request.json').write_text('{}');(p/'status.json').write_text(json.dumps({'state':'RUNNING','stages':{'Upstream':{'status':'RUNNING'},'Scanpy':{'status':'PENDING'}}}));return p

def test_stop(tmp_path):
    p=make(tmp_path)
    proc=subprocess.Popen([sys.executable,'-c','import time;time.sleep(60)',str(p)],start_new_session=True)
    try:
        (p/'pid').write_text(str(proc.pid));time.sleep(.1)
        assert activity(p)==(True,{proc.pid})
        with pytest.raises(ValueError):delete(tmp_path,[p])
        assert stop(tmp_path,p)
        proc.wait(timeout=5)
        s=reconcile(p);assert s['state']=='STOPPED';assert s['stages']['Upstream']['status']=='STOPPED';assert s['stages']['Scanpy']['status']=='SKIPPED'
        delete(tmp_path,[p]);assert not p.exists()
    finally:
        if proc.poll() is None:proc.kill();proc.wait()

def test_dependency_and_symlink(tmp_path):
    p=make(tmp_path);q=make(tmp_path,'20261215-161121-cfcea131');outside=tmp_path/'original';outside.mkdir();(outside/'keep').write_text('data');(p/'link').symlink_to(outside,target_is_directory=True)
    (q/'request.json').write_text(json.dumps({'input':str(p/'matrix')}))
    with pytest.raises(ValueError):delete(tmp_path,[p])
    delete(tmp_path,[p,q]);assert (outside/'keep').exists()

def test_stale(tmp_path):
    p=make(tmp_path);assert reconcile(p)['state']=='STOPPED'
