"""Synthetic archive and isolated coverage DB. No live services or production mutations."""
from pathlib import Path
import sys,shutil,tempfile,threading,time,io
from unittest.mock import patch
root=Path.cwd()
with tempfile.TemporaryDirectory(dir=root/'work/chronos-m') as tmp:
    dest=Path(tmp)/'outputs/Chronos-M'
    dest.mkdir(parents=True)
    for p in (root/'outputs/Chronos-M').glob('*.py'):shutil.copy(p,dest)
    sys.path.insert(0,str(dest))
    import discovery as d,coverage_plan as cp,inventory as inv,common as c,strategy as st
    assert c.WORK.is_relative_to(tmp)
    c.save(c.ARCHIVE,c.archive())
    d.http.urlopen=lambda *a,**kw:(_ for _ in ()).throw(AssertionError('network disabled'))
    with inv.db() as db:
        for j,p in enumerate(('no','ps','vista','ptf')):
            for i in range(10):
                db.execute('insert into tiles values(?,?,?,?,?,?,?,?,?,?)',(p,i+0.5,0.,0,0,'mock',0,j*10+i,0,0))
    todo=cp.tasks(8)
    assert len(todo)==8 and len({q[0] for q in todo})==4,todo
    no=[('no',i+.5,0.) for i in range(7)]
    ps=('ps',1.5,0.)
    calls=[]
    def fetch(q):
        calls.append(q)
        if q[0]=='no':raise TimeoutError('simulated')
        return []
    d.fetch=fetch
    logs=[]
    def expand(tasks,**kw):return d.expand(tasks,report=logs.append,**kw)
    settled=expand(no+[ps,ps])
    assert len(settled)==3 and len(calls)==3 and ps in settled and str(ps) in c.archive()['queries'],(calls,logs)
    cp.settle(settled)
    with inv.db() as db:
        assert db.execute('select sum(tries),sum(done) from tiles').fetchone()==(3,1)
    assert all(q[0]!='no' for q in cp.tasks(8,d.cooling()))
    assert expand(no+[ps])=={ps} and len(calls)==3
    assert 85<=next(iter(d.cooling().values()))<=90
    with patch.object(d.time,'time',return_value=time.time()+100):
        d.fetch=lambda q:[]
        assert expand(no[:1])==set(no[:1])
        assert not d.cooling()
    print('PASS provider diversity, two failures, cooldown and recovery, successful cache, exact tile accounting')
    def broken(q):raise ValueError('invalid schema')
    d.fetch=broken
    assert len(expand(no[1:5]))==4 and not d.cooling()
    gate=threading.Event()
    arrived=threading.Event()
    def slow(q):
        arrived.set()
        gate.wait(2)
        return [42] if q[0]=='sdruns' else []
    d.fetch=slow
    before=time.monotonic()
    assert expand([('sdruns',0,0)],budget=.06)==set() and time.monotonic()-before<.4
    arrived.clear()
    class Pause(Exception):pass
    def check():
        if arrived.is_set():raise Pause()
    before=time.monotonic()
    try:expand(no[2:4],check=check,budget=5)
    except Pause:pass
    else:raise AssertionError('pause lost')
    assert time.monotonic()-before<.5
    gate.set()
    for _ in range(100):
        if d._slots._value==4:break
        time.sleep(.01)
    assert d._slots._value==4
    assert not (c.WORK/'sdss-runs.json').exists()
    assert set(c.archive()['queries'])==set(map(str,[no[0],ps]))
    print('PASS schema failures stay local, budget and pause do not wait on blocked calls or commit stale responses')
    cp.plan=lambda *a:None
    intercepted=[]
    def intercept(tasks,check,report,budget):
        intercepted.append((tasks,budget))
        return set()
    d.expand=intercept
    st.refresh(lambda:None,logs.append,True)
    st.refresh(lambda:None,logs.append,False)
    assert [b for tasks,b in intercepted]==[15,30]
    with inv.db() as db:assert db.execute('select sum(tries),sum(done) from tiles').fetchone()==(3,1)
    print('PASS startup, later refresh and untouched unattempted targets')
