"""Exercise the real automatic controller in an isolated workspace without network."""
import tempfile,sys,shutil,collections
from pathlib import Path
root=Path.cwd()
with tempfile.TemporaryDirectory(dir=root/'work/chronos-m') as tmp:
    dest=Path(tmp)/'outputs/Chronos-M';dest.mkdir(parents=True)
    for p in (root/'outputs/Chronos-M').glob('*.py'):shutil.copy(p,dest)
    sys.path.insert(0,str(dest))
    import engine as en,preflight as pf,common as c,transport as net,priority as pr,strategy as st
    db=c.archive()
    jobs={}
    for i,name in enumerate(['PTF','PTF','iPTF','NEOWISE-R','NEOWISE-R','ZTF 792 mirror']):
        k=f'5500{i}-r-f{i}';db['fields']['f'+str(i)]=dict(name=name)
        ids=[]
        for j in range(2):
            e=f'a_{i}{j}';ids.append(e)
            db['rows'][e]=dict(name=name,obs=f'a{i}_{j}',chips=1,url=f'https://one/{i}{j}',alternates=[f'https://two/{i}{j}'] if i==5 else [])
        jobs[k]=ids
    c.save(c.ARCHIVE,db)
    keys=list(jobs)
    c.save(pr.INDEX,dict(groups={keys[1]:dict(kind='recovery',reason='test'),keys[3]:dict(kind='blind',reason='test')},extra={},scores={}))
    en.FLOOR=256
    en.queue=lambda:jobs
    en.schedule=lambda base,refresh:st.ordered(base)
    en.storage.resume=lambda *a:None
    en.storage.finalize=lambda *a:(0,0)
    en.storage.active=lambda:set()
    pr.catalog_rows=lambda:[e for v in jobs.values() for e in v]
    events=[]
    def sample(url,n,check,unit):
        check()
        events.append(url)
        if 'two' in url:return dict(speed=net.M*3)
        if 'one/2' in url:return dict(speed=net.M*2)
        if 'one/0' in url or 'one/1' in url:return dict(speed=net.M*.4)
        raise ConnectionError('offline')
    net.sample=sample
    st.refresh=lambda *a:events.append('discover')
    en.perform=lambda k,ids:events.append(('work',k))
    en.run(1)
    assert c.load(en.STATE)['phase']=='slow',c.load(en.STATE)
    assert set(c.load(en.route_health.REPORT)['deferred'])=={keys[i] for i in (0,3,4)}
    assert events[-2]=='discover' and events[-1]==('work',keys[5]),events
    assert c.load(pf.REPORT)['available']==3
    assert all(t.startswith('https:') for t in events[:-2])
    assert not c.load(c.HELD,{})
    c.save(c.HELD,{keys[1]:dict(speed='manual',minimum=.25)})
    en.STOP.unlink(missing_ok=True)
    events.clear()
    net.sample=lambda *a,**kw:dict(speed=net.M*2)
    en.run(0,True)
    assert c.load(pf.REPORT)['available']==5 and c.load(en.route_health.REPORT)['deferred']==[]
    assert c.load(en.STATE)['phase']=='paused' and events==[] and len(c.load(c.HELD))==1
    print('PASS: startup before discovery, isolated providers on shared hosts, best mirror, two gates, fresh preview, manual retention')
