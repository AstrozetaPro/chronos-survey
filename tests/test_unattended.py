"""Isolated controller tests with no science downloads, account or production data."""
from pathlib import Path
from unittest.mock import patch
from collections import Counter
import tempfile,sys,shutil,contextlib,io
with tempfile.TemporaryDirectory(dir='work/chronos-m') as tmp:
    root=Path(tmp).resolve()/'outputs/Chronos-M'
    root.mkdir(parents=True)
    for f in Path('outputs/Chronos-M').glob('*.py'):shutil.copy(f,root)
    sys.path.insert(0,str(root))
    import engine as e,storage as st
    assert e.ROOT==root
    assert st.FAULTS.is_relative_to(Path(tmp).resolve())
    e.RETRY_BASE=0
    e.strategy.refresh=lambda *a:None
    e.strategy.pick=lambda seq:0
    e.priority_reason=lambda *a:''
    e.strategy.lane=lambda k:'track' if k.startswith('track') else 'blind'
    def run(jobs,work,limit=0,refresh=None):
        e.queue=lambda:jobs
        e.schedule=refresh or (lambda jobs,refresh:jobs)
        e.perform=work
        e.STOP.unlink(missing_ok=True)
        with contextlib.redirect_stderr(io.StringIO()):
            e.run(limit)
        return e.load(e.STATE)
    def store(k,exp):
        p=e.path_for(exp)
        if not p.exists():
            p.write_bytes(k.encode())
            st.acquired(k,exp,p)
    store('old1',11);store('old2',12)
    data={'bad':[13],'archive':[14],'network':[15],'oversized':[16],'ok':[17]}
    calls=Counter()
    archive=Counter()
    def work(k,ids):
        calls[k]+=1
        if k=='bad':
            store(k,ids[0])
            raise ValueError('simulated bad pixels')
        if k=='archive':store(k,ids[0])
        if k=='network' and calls[k]<4:raise e.Unavailable('temporary')
        if k=='oversized':raise e.GroupTooLarge('large group')
    def finish(k,*args):
        archive[k]+=1
        if k=='archive':raise ValueError('simulated missing cutout')
    with patch.object(st,'finalize',finish):
        result=run(data,work)
        assert result['phase']=='partial',result
        assert result['round']==dict(total=5,limit=0,finished=2,failed=3,slow=0,marked=0,deferred=0),result
        assert calls=={'bad':2,'archive':2,'network':4,'oversized':1,'ok':1}
        assert archive=={'archive':2,'network':1,'ok':1}
        assert set(e.load(e.WORK/'round-errors.json')['groups'])=={'bad','archive','oversized'}
        assert st.capacity(st.active())
        assert st.active()=={'old1','old2','bad','archive'}
        assert e.path_for(13).read_bytes()==b'bad' and e.path_for(14).read_bytes()==b'archive'
        with patch.object(st,'FAULT_LIMIT',1):
            assert not st.capacity(st.active())
        with patch.object(st,'FAULT_GROUPS',1):
            assert not st.capacity(st.active())
        print('PASS fault isolation and bounded retries, no release of failed files')
        active=[]
        def execute(k,ids):active.append(k)
        i=0
        def expand(jobs,refresh):
            global i
            i+=1
            return {**jobs,**{'track'+str(j):[200+j] for j in range(i)},**{'blind'+str(j):[101+j] for j in range(i)}}
        with patch.object(e,'NEW_RECOVERIES',2):
            s=run({'base':[100]},execute,refresh=expand)
        assert s['phase']=='done' and len(active)==5 and len([k for k in active if k.startswith('track')])==3,(active,s)
        assert s['round']['finished']==s['round']['total']==5
        active.clear()
        def intermittent(jobs,refresh):
            if active:raise ValueError('simulated catalogue outage')
            return jobs
        s=run({'base':[100],'other':[101]},execute,refresh=intermittent)
        assert s['phase']=='done' and len(active)==2 and s['round']['finished']==2,s
        print('PASS finite round and catalogue refresh failure')
        def pause(k,ids):
            e.STOP.touch()
            e.check()
        s=run({'base':[100]},pause)
        assert s['phase']=='paused' and e.STOP.exists()
        usage=shutil.disk_usage(e.DATA)._replace(free=e.RESERVE-1)
        with patch.object(shutil,'disk_usage',return_value=usage):
            s=run({'base':[100]},pause)
        assert s['phase']=='disk'
        print('PASS pause and disk protection')
    # A bad batch journal should not prevent another group from being inspected.
    with st.inv.db() as c:
        c.executemany("insert into batches values(?,?,?,?)",[(k,'[]','verified',e.now()) for k in ('bad','old2')])
    def recover(k):
        if k=='bad':raise ValueError('simulated archive failure')
        assert k=='old2'
    with patch.object(st,'release',side_effect=recover) as action:
        errors=st.resume(e.check,print)
        assert list(errors)==['bad'] and action.call_count==2
    print('PASS startup archive fault isolation')
    assert st.release('old2')==(0,1)
    assert e.path_for(12).read_bytes()==b'old2'
    p=e.WORK/'814p.full.part'
    p.write_bytes(b'not valid FITS')
    with patch.object(e.transport,'transfer',return_value=None):
        try:e.transfer('invalid',814,dict(streams=1,speed=1e6))
        except ConnectionError:pass
        else:raise AssertionError('invalid FITS accepted')
    assert p.read_bytes()==b'not valid FITS' and e.load(p.with_suffix('.resume.json'))['validation_failed']
    print('PASS revised-plan ownership and invalid FITS checkpoint protection')
