"""Offline controller simulation: no network and no production writes."""
from pathlib import Path
import sys,tempfile,shutil
from collections import Counter
base=Path.cwd()
with tempfile.TemporaryDirectory(dir=base/'work/chronos-m') as tmp:
    root=Path(tmp)/'outputs/Chronos-M'
    root.mkdir(parents=True)
    for f in (base/'outputs/Chronos-M').glob('*.py'):shutil.copy(f,root)
    sys.path.insert(0,str(root))
    import common as c,engine as e,route_health as rh,transport as t,priority as p
    assert c.ROOT==root and rh.REPORT.parent==c.WORK
    calls=[]
    def urls(exp):
        names=['cadc'] if exp<200 else ['noirlab'] if exp<300 else ['cadc','irsa'] if exp<400 else ['ps']
        return [f'https://{n}/{exp}' for n in names]
    t.routes=urls
    def sample(url,n,check,unit):
        domain=t.host(url)
        calls.append((domain,int(url.rsplit('/',1)[1])))
        if domain=='noirlab':raise ConnectionError('timeout')
        return dict(url=url,streams=1,ranged=False,total=1024,speed=t.M)
    t.sample=sample
    def transfer(plan,*args):
        if t.host(plan['url'])=='cadc':raise t.Below('Measured 175 KiB/s')
        raise AssertionError('offline test only')
    t.transfer=transfer
    jobs={f'{55000+i}-r':[x] for i,x in enumerate([100,101,102,103,200,201,202,203,300,400,104])}
    keys=list(jobs)
    g={keys[i]:dict(kind='blind',reason='high') for i in (0,1,2,4,6)}
    c.save(p.INDEX,dict(groups=g,extra={},scores={}))
    e.queue=lambda:jobs
    e.schedule=lambda j,refresh=False:j
    e.FLOOR=256
    e.MINIMUM=1
    c.path_for(104).write_bytes(b'cached')
    succeeded=[]
    def perform(k,ids):
        x=ids[0]
        if x<300 and x!=104:e.download(k,ids)
        elif x!=104:e.probe(k,x)
        succeeded.append(x)
    e.perform=perform
    e.storage.finalize=lambda *args:(0,0)
    e.run(0)
    print(calls,succeeded,c.load(e.STATE))
    assert Counter(k for k,_ in calls)=={'cadc':2,'noirlab':2,'irsa':1,'ps':1}
    assert set(succeeded)=={300,400,104}
    assert set(c.load(e.HELD))=={keys[i] for i in (0,1,4)}
    report=c.load(rh.REPORT)
    assert set(report['deferred'])=={keys[i] for i in (2,3,5,6,7)}
    assert c.load(e.STATE)['phase']=='slow'
    health=rh.Round(1,.25,print)
    assert health.allows('cadc',1)
    for x in (100,100,100):health.failed('cadc',x,1,'slow')
    assert health.allows('cadc',1)
    health.success('cadc',1)
    health.failed('cadc',101,1,'slow')
    assert health.allows('cadc',1)
    health.failed('cadc',102,1,'slow')
    assert health.allows('cadc',.25) and not health.allows('cadc',1)
    assert not health.blocked('xxx',[104],1)
    assert not health.blocked('xxx',[300],1)
    health.failed('cadc',105,.25,'slow')
    health.failed('cadc',106,.25,'slow')
    assert not health.allows('cadc',.25) and health.allows('cadc',0)
    for i in (100,101,102):
        try:
            t.sample=lambda *args:(_ for _ in ()).throw(t.Invalid('HTTP 404'))
            t.select(i+300,1,lambda:None,lambda *a:None,health)
        except t.Invalid:pass
    assert health.allows('ps',1)
    print('PASS: download slowdown, outage during probe, no repeated retries, mirrors, local data, separate priority, single-file errors, fresh round')
