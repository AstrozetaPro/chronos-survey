"""Local-only browser UI. Closing a tab does not interrupt the worker."""
import fcntl
import json
import os
import shutil
import subprocess
import sys
import threading
import time
from http.server import BaseHTTPRequestHandler,ThreadingHTTPServer
from urllib.parse import urlparse,parse_qs
import inventory
from common import *

PORT=18736
URL=f'http://127.0.0.1:{PORT}'
STATE=WORK/'state.json'
STOP=WORK/'pause'
LOG=ROOT/'activity.log'
guard=threading.Lock()
child=None
import priority as ranking

def running():
    if child is not None and child.poll() is None:return True
    with (WORK/'engine.lock').open('a') as handle:
        try:fcntl.flock(handle,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError:return True
    return False

def command(action,limit,minimum=1,selected='',floor=None,hsc=False,hsc_band=''):
    global child
    with guard:
        if action=='pause':
            if running(): STOP.touch()
        elif action in ('start','probe','manual'):
            if running():return
            if not (action=='start' and hsc is True):hsc_band=''
            if hsc_band not in ('','G','R','I','Z','Y'):raise ValueError('Invalid HSC band')
            if limit not in (0,1,3,5):raise ValueError('Invalid group limit')
            if minimum not in SPEEDS:raise ValueError('Invalid minimum speed')
            if floor is not None:
                if floor not in FLOORS:raise ValueError('Invalid priority speed threshold')
                save(POLICY,dict(floor=floor))
            if action=='manual':
                queued=schedule(queue())
                deferred=load(WORK/'route-health.json',{}).get('deferred',[])
                allowed=selected in load(HELD,{}) or (selected in deferred and selected in ranking.index()['groups'])
                if selected not in queued or not allowed or (RESULT/(selected+'.summary.json')).exists():
                    raise ValueError('Select a valid held group')
                limit=1
            else:selected=''
            STOP.unlink(missing_ok=True)
            requested=action=='start' and hsc is True
            save(WORK/'hsc-round.json',dict(selected=requested,band=hsc_band,time=now(),phase='waiting' if requested else 'off',
                message='Selected. Waiting for speed tests and saved downloads' if requested else 'No new HSC images requested'))
            save(STATE,dict(phase='starting',job='',detail='Preparing speed test' if action=='probe' else 'Preparing queue',time=now(),minimum=minimum))
            env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1',OPENBLAS_NUM_THREADS='1',
                     OMP_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')
            env.pop('CHRONOS_HSC_ONCE',None)
            env.pop('CHRONOS_HSC_BAND',None)
            if requested:
                env['CHRONOS_HSC_ONCE']='1'
                if hsc_band:env['CHRONOS_HSC_BAND']=hsc_band
            with (WORK/'engine.log').open('a') as log:
                child=subprocess.Popen([sys.executable,'-u',str(ROOT/'engine.py'),str(limit),str(minimum),action,selected],
                    cwd=ROOT,stdout=log,stderr=subprocess.STDOUT,env=env,start_new_session=True)
        else:raise ValueError('Invalid control')

@lru_cache(maxsize=2)
def expanded_catalog(token):
    import discovery
    db=archive()
    names=sorted({n for mod in discovery.ADAPTERS.values() for n in mod.NAMES})
    info={n:dict(name=n,records=0,groups=0,screening=0) for n in names}
    for row in db['rows'].values():
        item=info.get(row['name'])
        if item is None:continue
        item['records']+=1
        if row.get('combined',1)>1 or not row.get('orbit_safe',True):item['screening']+=1
    for ids in db['jobs'].values():
        if not ids:continue
        item=info.get(db['rows'][ids[0]]['name'])
        if item:item['groups']+=1
    return sorted(info.values(),key=lambda item:-item['groups'])

def status():
    live=running()
    s=load(STATE,dict(phase='idle',job='',detail='Ready. Start a run to search public archives'))
    if live and STOP.exists():s['phase']='pausing'
    if not live and s['phase'] in ('starting','hsc','preflight','discover','archive','probing','download','detect','follow','link','catalog','retry','pausing'):
        s.update(phase='paused',detail='Run interrupted. Resume from saved progress')
    done=load(ROOT/'dashboard.json',{'batches':[]})
    done_keys={g['key'] for g in done['batches']}
    import strategy
    JOBS=schedule(queue())
    rank=ranking.index()
    db=archive()
    arcs=load(ARCS,{})
    import focus
    targets=focus.targets()
    s['focus']=[dict(id=name,parents=t['parents'],points=len(t['observations']),
                     rms=round(t['rms'],3),stable=t['free_bound'],generation=arcs.get(name,{}).get('generation',0))
                for name,t in targets.items()]
    s['errors']=load(WORK/'round-errors.json',{}).get('groups',{})
    static={r['id'] for r in done.get('rows',[]) if r.get('screening')=='static'}
    s.update(inventory=inventory.stats(),floor=load(POLICY,{}).get('floor',64))
    s.update(indexed=rank.get('records',0),fieldNames={k:r['name'] for k,r in db['fields'].items()},
             lanes=load(PLAN,{}),extensions=[dict(id=k,round=v['generation'],hits=len(v['observations']),rms=round(v['rms'],3)) for k,v in arcs.items() if k not in static])
    ids=JOBS.get(s.get('job'),[])
    files=[path_for(e) for e in ids]
    full=[p for p in files if p.is_file()]
    sizes={}
    for exp in ids:
        try:sizes[exp]=(WORK/f'{exp}p.full.part').stat().st_size
        except FileNotFoundError:pass
    completed=[0]*(chip_count(ids[0]) if ids else 36)
    for exp in ids:
        for src in WORK.glob(f'{exp}-??.npz'):
            completed[int(src.stem[-2:])]+=1
    held=load(HELD,{})
    chosen=[]
    manual=[]
    for k,v in JOBS.items():
        if k in done_keys:continue
        item=dict(key=k,day=date(k.split('-')[0]),count=len(v),source=source(k),reason=priority_reason(k,v,JOBS))
        g=ranking.index()['groups'].get(k,{})
        item.update(focus=g.get('focus',{}),kind=g.get('kind',''),candidates=g.get('candidates',[]),matched=[physical(e) if external(e) else e for e in g.get('exposures',{})],targeted='-follow' in k)
        if k in held:
            missing=[e for e in v if not path_for(e).exists()]
            item.update(held[k],remaining=len(missing),size=sum(map(estimate,missing)))
            item['reason']=g.get('reason',item['reason'])
            manual.append(item)
        else:chosen.append(item)
    available={g['key']:g for g in chosen}
    chosen=[available[k] for k in strategy.ordered({k:JOBS[k] for k in available})]
    import preflight
    report=load(preflight.REPORT,{})
    report.pop('rates',None)
    for row in report.get('lines',[]):
        if row['name']=='Subaru HSC':
            row['local']=sum(1 for e,r in db['rows'].items() if r.get('local_only') and path_for(e).is_file())
            row['groups']=sum(1 for item in chosen if item['source']=='Subaru HSC')
    s['expanded']=expanded_catalog(ARCHIVE.stat().st_mtime_ns if ARCHIVE.exists() else 0)
    s['benchmark']=report
    s['hscImport']=load(WORK/'hsc-import.json',{})
    hsc=load(WORK/'hsc-round.json',{})
    if not live and hsc.get('phase') in ('waiting','receiving'):
        hsc.update(phase='deferred',message='Run stopped, HSC incomplete. Select again next run.')
    s['hscRound']=hsc
    s['hscQueued']=sum(g['source']=='Subaru HSC' for g in chosen)
    import storage
    s['unfinished']=[]
    outstanding=storage.active()
    parked=load(storage.FAULTS,{})
    s['canOpen']=storage.capacity(outstanding)
    s['parkLimit']=storage.PARK_LIMIT
    s['hscPresets']=list(load(WORK/'hsc-presets.json',{}))
    for k in sorted(outstanding):
        group=JOBS.get(k,[])
        complete=sum(path_for(e).is_file() for e in group)
        partial=0
        for marker in WORK.glob('*.owner.json'):
            owner=load(marker,{})
            if owner.get('batch')!=k:continue
            try:partial+=(WORK/owner['part']).stat().st_size
            except FileNotFoundError:pass
        s['unfinished'].append(dict(key=k,source=source(k),full=complete,count=len(group),partial=partial,
            manual=k in held,parked=k in parked,reason=held.get(k,{}).get('speed') or s.get('blockedReasons',{}).get(k,'')))
    if not live and s.get('phase')=='failed' and s.get('detail','').startswith('Two groups have partial downloads'):
        s.update(phase='blocked',job='',detail='Two downloads saved. Resume to retest and continue eligible groups. Approve held groups separately.')
    if not live and s['phase']=='blocked' and s['canOpen']:
        s.update(phase='paused',job='',detail='Two downloads paused the last run. You can resume now. Slow groups stay on disk.')
    routes=load(WORK/'route-health.json',{})
    deferred=set(routes.get('deferred',[]))
    for g in s['unfinished']:
        g['deferred']=g['key'] in deferred
    for g in chosen:g['deferred']=g['key'] in deferred
    chosen.sort(key=lambda g:(g['deferred'],g['key'] not in outstanding))
    temporary=[]
    for g in chosen:
        if g['deferred'] and g['reason']:
            missing=[e for e in JOBS[g['key']] if not path_for(e).exists()]
            if missing:temporary.append(dict(g,remaining=len(missing),size=sum(map(estimate,missing)),speed='Route deferred · Retest next run',time=report.get('time',now())))
    s['temporary']=temporary
    s.update(routeHealth=routes.get('lines',[]),deferred=sum(g['deferred'] for g in chosen))
    s.update(manual=manual,per_file=estimate(ids[0]) if ids else 375000000)
    s.update(live=live,queue=chosen,available=len(JOBS),completed=len(done_keys-set(LOCAL)),
             file_count=len(full),partial=sizes,total_files=len(ids),chips=completed,
             bytes=sum(p.stat().st_size for p in full)+sum(sizes.values()),free=shutil.disk_usage(DATA).free,
             revision=done.get('updated'),ts=time.time())
    return s

class Handler(BaseHTTPRequestHandler):
    def reply(self,body,kind='application/json',code=200):
        if not isinstance(body,bytes):body=json.dumps(body,ensure_ascii=False).encode()
        self.send_response(code)
        self.send_header('Content-Type',kind+'; charset=utf-8')
        self.send_header('Cache-Control','no-store')
        self.send_header('Content-Length',str(len(body)))
        self.end_headers()
        self.wfile.write(body)
    def valid(self):
        return self.headers.get('Host') in (f'127.0.0.1:{PORT}',f'localhost:{PORT}')
    def do_GET(self):
        if not self.valid():return self.reply({},code=403)
        path=urlparse(self.path).path
        if path=='/api/lookup':
            try:
                query=parse_qs(urlparse(self.path).query)
                return self.reply(inventory.lookup(float(query['ra'][0]),float(query['dec'][0]),query['day'][0],int(query['span'][0])))
            except (KeyError,ValueError,OverflowError):return self.reply({},code=400)
        if path=='/api/status':return self.reply(status())
        if path=='/api/summary':return self.reply((ROOT/'dashboard.json').read_bytes())
        if path=='/api/log':
            lines=LOG.read_text().splitlines() if LOG.exists() else []
            return self.reply(lines[-100:][::-1])
        if path=='/':return self.reply((ROOT/'index.html').read_bytes(),'text/html')
        return self.reply({},code=404)
    def do_POST(self):
        if not self.valid() or self.headers.get('X-Chronos')!='local' or self.path not in ('/api/start','/api/pause','/api/probe','/api/manual'):
            return self.reply({},code=403)
        try:
            length=int(self.headers.get('Content-Length',0))
            if length>256 or length<0:raise ValueError()
            data=json.loads(self.rfile.read(length))
            command(self.path.split('/')[-1],int(data.get('limit',0)),float(data.get('minimum',1)),data.get('selected',''),data.get('floor'),data.get('hsc',False),data.get('hscBand',''))
            self.reply(status())
        except (ValueError,TypeError,AttributeError):self.reply({},code=400)
    def log_message(self,*args):pass

def initialize():
    if not ARCHIVE.exists():
        save(ARCHIVE,archive())
    if not (ROOT/'dashboard.json').exists():
        from summary import rebuild
        rebuild()
    ranking.build(queue())

if __name__=='__main__':
    initialize()
    print(URL,flush=True)
    ThreadingHTTPServer(('127.0.0.1',PORT),Handler).serve_forever()
