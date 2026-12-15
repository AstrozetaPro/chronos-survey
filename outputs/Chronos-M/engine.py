"""Multi-survey batch controller. The UI is the only production start trigger."""
import fcntl,socket
import os
import shutil
import subprocess
import sys
import time
import traceback
from common import *
from prepare import prepare
from summary import finish,rebuild
import priority as ranking
import preflight,strategy,transport,discovery,inventory,storage,route_health
from http.client import HTTPException

STOP=WORK/'pause'
STATE=WORK/'state.json'
LOG=ROOT/'activity.log'
class Pause(Exception):pass
class DiskLimit(Exception):pass
class SlowSource(Exception):pass
class Unavailable(ConnectionError):pass
class ArchiveFailure(Exception):pass
FLOOR=64
def threshold(key):
    if key==MANUAL:return 0
    if ranking.index()['groups'].get(key):return min(MINIMUM,FLOOR/1024)
    return MINIMUM

def migrate(floor):
    # Requeue only previously measured groups that now satisfy the priority speed rule.
    items=load(HELD,{})
    released=[]
    for k,r in list(items.items()):
        m=re.search(r'([0-9.]+) (KiB|MiB)/s',r['speed'])
        if r.get('unavailable') or not m:continue
        if float(m[1])*(1024 if m[2]=='MiB' else 1)>=floor and r['minimum']*1024>floor:
            released.append(k)
            del items[k]
    if released:
        save(HELD,items)
        note('Priority threshold changed. Retesting '+', '.join(released))
    return released
MIB=1024**2
MINIMUM=1
WINDOW=20
MANUAL=""
HEALTH=None
ROUND=None
NEW_RECOVERIES=64
RETRY_BASE=15
class GroupTooLarge(Exception):pass

def note(msg):
    with LOG.open('a') as stream:
        print(now(),msg,file=stream,flush=True)

def state(phase,job='',detail='',**more):
    if ROUND is not None:more['round']=ROUND
    save(STATE,dict(phase=phase,job=job,detail=detail,time=now(),minimum=MINIMUM,**more))

def check():
    if STOP.exists():raise Pause()

def url_for(exp):
    return transport.routes(exp)[0]

def rate(speed):
    return f'{speed/MIB:.2f} MiB/s' if speed>=MIB else f'{speed/1024:.0f} KiB/s'

def probe(key,exp):
    check()
    def report(domain,n):
        state('probing',key,f'{source(key)} · {domain} · {n} stream speed test')
    try:
        plan=transport.select(exp,threshold(key),check,report,health=HEALTH)
    except transport.Below as exc:raise SlowSource(str(exc)) from exc
    except (HTTPException,TimeoutError,socket.timeout) as exc:raise ConnectionError('Connection timed out') from exc
    except transport.Invalid as exc:raise Unavailable(str(exc)) from exc
    inventory.event(exp,"probe",plan["speed"],transport.host(plan["url"]))
    note(f"{exp} {transport.host(plan['url'])} {plan['streams']} streams passed the speed test, {rate(plan['speed'])}")
    return plan

def transfer(key,exp,plan):
    from astropy.io import fits
    final=path_for(exp)
    if final.exists():return
    part=WORK/f"{exp}p.full.part"
    resume=part.with_suffix('.resume.json')
    owner=part.with_suffix('.owner.json')
    if part.exists() and load(owner,{}).get('batch',key)!=key:
        raise ArchiveFailure('Another group has a partial download. Keeping it intact')
    save(owner,dict(batch=key,part=part.name))
    original=part.stat().st_size if part.exists() else 0
    def guard():
        check()
        if shutil.disk_usage(DATA).free<RESERVE:raise DiskLimit()
    def report(speed):
        state('download',key,'Downloading',transfers=[exp],streams=plan['streams'],
              sample=f"{plan['streams']} streams · {rate(speed)}"+(' · Manual override' if key==MANUAL else ''))
    report(plan['speed'])
    try:
        transport.transfer(plan,part,threshold(key),guard,report,WINDOW)
    except transport.Below as exc:
        if not original:
            part.unlink(missing_ok=True)
            resume.unlink(missing_ok=True)
            owner.unlink(missing_ok=True)
        if HEALTH:HEALTH.failed(transport.host(plan['url']),exp,threshold(key),'slow')
        raise SlowSource(str(exc)) from exc
    except (TimeoutError,socket.timeout,HTTPException,ConnectionError) as exc:
        if HEALTH:HEALTH.failed(transport.host(plan['url']),exp,threshold(key),'offline')
        raise ConnectionError('Transfer interrupted') from exc
    except transport.Invalid as exc:raise Unavailable(str(exc)) from exc
    try:
        transport.unpack(part,guard)
        with fits.open(part) as hd:
            if external(exp):
                import imaging
                imaging.validate(hd,exp)
                info=hd[-1].fileinfo()
                if part.stat().st_size<info['datLoc']+info['datSpan']:raise ValueError('Truncated image')
            elif ztf(exp):
                from ztf import validate
                validate(hd,exp)
                if part.stat().st_size < hd[0].fileinfo()['datLoc']+hd[0].fileinfo()['datSpan']:
                    raise ValueError('Incomplete ZTF file')
            else:
                if len(hd)!=37 or int(hd[1].header['EXPNUM'])!=exp:
                    raise ValueError("Exposure ID or CCD count mismatch")
                for idx,h in enumerate(hd[1:]):
                    if h.name.lower()!=f'ccd{idx:02}' or h.shape!=(4644,2112):
                        raise ValueError("CCD size mismatch")
                hd[36].section[-1:,-1:]
    except (Pause,DiskLimit):raise
    except Exception as exc:
        # Keep the interrupted file in place. Invalidate only the resume identity:
        # transport will stage a fresh copy without truncating this one on a
        # failed connection or a stop during the next attempt.
        save(resume,dict(validation_failed=True))
        raise ConnectionError(f"{exp} File check failed. Download queued again") from exc
    if final.exists() or final.is_symlink():raise ArchiveFailure('Destination already exists. Keeping local file')
    part.replace(final)
    reason='Manual override' if key==MANUAL else ('High priority, difficult to retrieve' if threshold(key)<MINIMUM and plan['speed']<128*1024 else '')
    storage.acquired(key,exp,final,reason)
    if HEALTH:HEALTH.success(transport.host(plan['url']),threshold(key),exp)
    resume.unlink(missing_ok=True)
    owner.unlink(missing_ok=True)
    note(f"Exposure {exp} Download complete, {final.stat().st_size/1e6:.1f} MB")

def download(key,ids):
    missing=[e for e in ids if not path_for(e).exists()]
    if missing:
        free=shutil.disk_usage(DATA).free
        if free<=RESERVE:raise DiskLimit()
        if free<RESERVE+sum(map(estimate,missing)):
            raise GroupTooLarge('Insufficient space for this group. Trying a smaller group')
    for exp in missing:
        try:
            plan=probe(key,exp)
            check()
            transfer(key,exp,plan)
        except (ConnectionError,HTTPException,TimeoutError,socket.timeout) as exc:
            inventory.event(exp,'unavailable',None,str(exc))
            raise Unavailable(str(exc)) from exc
        except SlowSource as exc:
            inventory.event(exp,'slow',None,str(exc))
            raise

def perform(key,ids):
    from tracks import link,classify
    pending=WORK/(key+'.pending.json')
    if (RESULT/(key+'.json')).exists():
        finish(load(RESULT/(key+'.json')))
        rebuild()
        return
    if not pending.exists():
        download(key,ids)
        check()
        def report(exp,chip,errors):
            state('detect',key,f'{source(key)} · {physical(exp)[:24]} · CCD {chip:02}' if external(exp) else f'ZTF 792 · CCD 01 quadrant 1 · {exp[4:18]}' if ztf(exp) else f'Exposure {exp}  ·  CCD {chip:02}',failed=len(errors))
        state('detect',key,'Extracting sources and calibrating coordinates')
        errors=prepare(ids,report,STOP.exists)
        check()
        if errors:
            note(f"{key} Found {len(errors)} CCD tiles requiring registration")
            errors=prepare(ids,report,STOP.exists)
            check()
            if errors:
                save(WORK/(key+'.errors.json'),errors)
                raise ValueError(f"{len(errors)} CCD tiles failed quality checks. See the error log")
        if ranking.index()['groups'].get(key,{}).get('kind')=='recovery':
            state('follow',key,'Checking detections near predicted positions')
            diagnostic=ranking.assess(key,ids,check)
            check()
            if '-follow' in key:
                record=dict(batch=key,ids=ids,tested=0,tracks=[],finished=now(),**diagnostic)
                save(RESULT/(key+'.json'),record)
                finish(record)
                rebuild()
                note(f"{key} Targeted check {record['checks']} checks, {record['leads']} nearby detections pending confirmation")
                return
        if '-follow' in key:raise ValueError('Missing follow-up predictions. Skipping blind search')
        state('link',key,'Combining sources in the same field')
        def progress(i,total,trials):
            state('link',key,f'Tested {trials:,} trial tracks',step=i,total=total)
        record=link(key,ids,progress,STOP.exists)
        check()
        if record is None:raise Pause()
        save(pending,record)
    check()
    state('catalog',key,'Removing stationary sources and checking SkyBoT')
    record=load(pending)
    try:
        classify(record)
    except (subprocess.CalledProcessError,UnicodeError) as exc:
        raise ConnectionError("SkyBoT temporarily unavailable") from exc
    except ValueError as exc:
        if 'SkyBoT' not in str(exc):raise
        raise ConnectionError(str(exc)) from exc
    finish(record)
    rebuild()
    pending.unlink(missing_ok=True)
    note(f"{key} Completed. Tested {record['tested']:,} trial tracks")

def run(limit,test_only=False,hsc=False):
    global HEALTH,ROUND
    ROUND=None
    current=''
    finished=0
    hsc_pending=bool(hsc and not test_only and not MANUAL)
    band=os.environ.pop('CHRONOS_HSC_BAND','') if hsc_pending else ''
    if band not in ('G','R','I','Z','Y'):band=''
    def hsc_status(phase,msg):
        save(WORK/'hsc-round.json',dict(time=now(),selected=True,band=band,phase=phase,message=msg))
        if phase!='receiving':note('HSC · '+msg)
    def try_hsc():
        nonlocal hsc_pending
        if not hsc_pending:return False
        check()
        if shutil.disk_usage(DATA).free<RESERVE+1024**3:
            hsc_pending=False
            hsc_status('deferred','HSC Insufficient scratch space for import. Skipped to keep 15 GiB free')
            return False
        hsc_pending=False
        import hsc_access
        def report(msg):
            state('hsc',detail=msg)
            hsc_status('receiving',msg)
        try:
            before=set(archive()['jobs'])
            if band:
                presets=load(WORK/'hsc-presets.json',{})
                if band in presets:
                    hsc_status('finished',f'COSMOS {band} Already imported. Choose another band or select a field in Terminal.')
                    return True
                result=hsc_access.workbench(MINIMUM,check,report,preset=band)
                if (result['accepted'] or result.get('duplicates')) and not result['rejected']:
                    presets[band]=dict(time=now(),accepted=result['accepted'])
                    save(WORK/'hsc-presets.json',presets)
            else:result=hsc_access.workbench(MINIMUM,check,report)
            added=sum(source(k)=='Subaru HSC' for k in set(archive()['jobs'])-before)
            reason=max(result.get('reasons') or {},key=result.get('reasons',{}).get,default='')
            hsc_status('finished' if result['accepted'] or result.get('duplicates') else 'failed',f"Imported {result['accepted']} images, duplicates {result.get('duplicates',0)} images, rejected {result['rejected']} images, added {added} groups"+(' · '+reason if reason else ''))
        except Pause:
            hsc_status('deferred','Download paused. Select HSC again on the next run')
            raise
        except Exception as exc:
            hsc_status('failed','Incomplete this run. Continuing with other sources · '+str(exc)[:100])
        check()
        return True
    manual_deferred=MANUAL and MANUAL in load(route_health.REPORT,{}).get('deferred',[])
    health=route_health.Round(MINIMUM,min(MINIMUM,FLOOR/1024),note,reset=not MANUAL)
    HEALTH=None if MANUAL or test_only else health
    failures={}
    def failed(k,exc):
        failures[k]=str(exc)[:300]
        note(f'{k} Incomplete. Keeping existing files and continuing with other groups · {failures[k]}')
        save(WORK/'round-errors.json',dict(time=now(),groups=failures))
    try:
        profile=None
        def benchmark():
            nonlocal profile
            if MANUAL or not ARCHIVE.exists():return
            def progress(i,n,msg):
                state('preflight',detail=msg,step=i,total=n)
                if i:note(f'Startup speed test {i}/{n} · {msg}')
            try:profile=preflight.measure(health,MINIMUM,min(MINIMUM,FLOOR/1024),check,progress,profile)
            except Pause:raise
            except Exception as exc:
                if test_only:raise
                note(f'Speed test interrupted. Keeping results and checking each group · {exc}')
                check()
        def discover(initial):
            def report(msg):
                note(msg)
                state('discover',detail=msg)
            state('discover',detail='Searching new fields and nights around candidate detections')
            try:strategy.refresh(check,report,initial)
            except Pause:raise
            except Exception as exc:note(f'Using cached catalog · {exc}')
            check()
        benchmark()
        if not test_only:
            if shutil.disk_usage(DATA).free<=RESERVE:raise DiskLimit()
            save(WORK/'round-errors.json',dict(time=now(),groups={}))
            for k,msg in (storage.resume(check,lambda msg:state('archive',detail=msg)) or {}).items():
                failed(k,'Could not resume archiving · '+msg)
            if not MANUAL:
                migrate(FLOOR)
                if hsc_pending:
                    hsc_status('waiting','Selected. Eligible downloads resume first. Slow and held groups stay on disk')
                discover(True)
                benchmark()
        base=queue()
        try:jobs=schedule(base,refresh=True)
        except Exception as exc:
            if not ranking.index().get('groups'):raise
            note(f'Plan update failed. Continuing with the current index · {exc}')
            jobs=schedule(base)
        held=load(HELD,{})
        ready=[(k,v) for k,v in jobs.items() if not (RESULT/(k+'.summary.json')).exists()]
        if profile:
            items=[(0,k,v,0) for k,v in ready if k not in held]
            rates=preflight.plan(profile,health,items,threshold)
            msg=f"Speed test complete · {len(rates)} groups ready, {len(items)-len(rates)} groups deferred, {len(held)} groups awaiting approval"
            note(msg)
            if test_only:
                health.partition(items,threshold)
                STOP.touch()
                state('paused',detail='Speed test only · '+msg)
                return
            jobs=strategy.ordered(jobs)
        if test_only:
            seen=set()
            reports=[]
            for current,ids in ready:
                name=source(current)
                endpoint=strategy.endpoint(ids[0])
                if endpoint in seen:continue
                if name in seen:continue
                exp=next((e for e in ids if not path_for(e).exists()),None)
                if exp is None:continue
                seen.add(endpoint)
                try:
                    plan=probe(current,exp)
                    msg=f"{plan['streams']} streams {rate(plan['speed'])}, passed"
                except (ConnectionError,SlowSource,ValueError) as exc:msg=str(exc)
                reports.append(name+' '+msg)
                note('Speed test only · '+reports[-1])
            STOP.touch()
            msg=' / '.join(reports) or 'No pending downloads'
            state('paused',detail=msg)
            note('Speed test only · '+msg)
            return
        if MANUAL:
            if MANUAL not in dict(ready) or not (MANUAL in held or (manual_deferred and MANUAL in ranking.index()['groups'])):raise ValueError('This group is not awaiting approval')
            ready=[(MANUAL,jobs[MANUAL])]
        else:
            ready=[(k,v) for k,v in ready if k not in held]
        ready.sort(key=lambda job: not ((WORK/(job[0]+'.pending.json')).exists() or all(path_for(e).exists() for e in job[1])))
        note(f'One-time override {MANUAL}' if MANUAL else f'Automatic queue {len(ready)} groups. Completion limit {limit or "unlimited"}')
        slow=marked=finished=0
        skipped={}
        attempted=set()
        unavailable={}
        deferred=health.deferred
        admitted={k for k,_ in ready}|set(failures)
        additions=0
        ROUND=dict(limit=limit)
        def update_counts():
            ROUND.update(total=len(admitted),finished=finished,failed=len(failures),
                         slow=slow,marked=marked,deferred=len(deferred))
        update_counts()
        last_arc=ARCS.stat().st_mtime_ns if ARCS.exists() else 0
        # A failed endpoint goes to the back. Other eligible groups can keep running.
        todo=[(0,k,ids,0) for k,ids in ready]
        capacity_blocked=False
        conflicts=set()
        while (todo or hsc_pending) and (not limit or finished<limit):
            check()
            if health.dirty:
                todo,parked=health.partition(todo,threshold)
                for _,k,group,_ in parked:
                    # Only exposures actually tested and unreachable require manual release.
                    reason=priority_reason(k,group,jobs)
                    if k in unavailable:storage.park(k,unavailable[k])
                    if k in unavailable and reason:
                        held[k]=dict(reason=reason,speed='Connection failed · '+unavailable[k],minimum=threshold(k),unavailable=True,time=now())
                        marked+=1
                        slow+=1
                        deferred.discard(k)
                        note(f'{k} Connection failed and route suspended. Awaiting approval')
                        save(HELD,held)
                health.publish()
            update_counts()
            outstanding=storage.active()
            owners=storage.partial_owners()
            def overlaps(item):
                _,k,group,_=item
                return any(owners.get(str(e),k)!=k for e in group)
            usable=[i for i,t in enumerate(todo) if not owners or not overlaps(t)]
            room=storage.capacity(outstanding)
            tick=time.time()
            waiting=[i for i in usable if todo[i][1] in outstanding and (not room or todo[i][0]<=tick)]
            if not waiting and room and hsc_pending:
                if try_hsc():
                    try:
                        base=queue()
                        jobs=schedule(base,refresh=True)
                    except Exception as exc:
                        note(f'HSC Queue update failed. Continuing with current plan · {exc}')
                        continue
                    scheduled={t[1] for t in todo}
                    for k,group in jobs.items():
                        if source(k)!='Subaru HSC' or k in scheduled or k in attempted or k in held:continue
                        if not (RESULT/(k+'.summary.json')).exists():
                            admitted.add(k)
                            todo.append((0,k,group,0))
                    health.dirty=True
                    continue
            if not todo:
                capacity_blocked=not room and hsc_pending
                break
            if not waiting and not room:
                # Processing already local files cannot create a further download.
                usable=[i for i in usable if storage.local_job(todo[i][1],todo[i][2])]
                if not usable:
                    capacity_blocked=True
                    break
            if not usable:
                conflicts={t[1] for t in todo}
                note(f'{len(conflicts)} groups overlap saved downloads. Deferred to avoid overwriting files')
                break
            if waiting:
                index=min(waiting,key=lambda i:todo[i][0])
            elif MANUAL:index=usable[0]
            else:index=usable[strategy.pick([todo[i] for i in usable])]
            due,current,ids,attempt=todo.pop(index)
            attempted.add(current)
            if due>time.time():
                state('retry',current,'Waiting to retry',retry_at=due)
                while time.time()<due:
                    check()
                    time.sleep(min(1,max(0,due-time.time())))
            try:
                check()
                if shutil.disk_usage(DATA).free<=RESERVE:raise DiskLimit()
                perform(current,ids)
                try:
                    state('archive',current,'Saving measurements and candidate cutouts')
                    released,kept=storage.finalize(current,ids,check,lambda msg:state('archive',current,msg)) or (0,0)
                    note(f'{current} Archive complete · Freed {released/MIB:.1f} MiB · Protected {kept} images')
                except (Pause,DiskLimit):raise
                except Exception as exc:raise ArchiveFailure(f'Archive incomplete. Cleanup stopped · {exc}') from exc
                unavailable.pop(current,None)
                finished+=1
                update_counts()
                if current in held:
                    del held[current]
                    save(HELD,held)
            except SlowSource as exc:
                slow+=1
                storage.park(current,exc)
                reason=priority_reason(current,ids,jobs)
                if reason:
                    held[current]=dict(reason=reason,speed=str(exc),minimum=threshold(current),time=now())
                    save(HELD,held)
                    marked+=1
                else:skipped[current]=dict(speed=str(exc),minimum=MINIMUM,time=now())
                note(f'{current} {exc}, '+('Moved to approval queue · '+reason if reason else 'Skipped this run'))
                continue
            except (Pause,DiskLimit):raise
            except Exception as exc:
                check()
                if shutil.disk_usage(DATA).free<=RESERVE:raise DiskLimit()
                storage.park(current,exc)
                network=isinstance(exc,(ConnectionError,TimeoutError,HTTPException))
                retries=0 if isinstance(exc,GroupTooLarge) else (3 if network else 1)
                if isinstance(exc,Unavailable):unavailable[current]=str(exc)
                if attempt<retries:
                    delay=RETRY_BASE*2**attempt if network else 0
                    note(f'{current} {exc}, Queued at the end for retry {attempt+1}/{retries}')
                    todo.append((time.time()+delay,current,ids,attempt+1))
                elif isinstance(exc,Unavailable) and priority_reason(current,ids,jobs):
                    reason=priority_reason(current,ids,jobs)
                    held[current]=dict(reason=reason,speed='Connection failed · '+str(exc),minimum=threshold(current),unavailable=True,time=now())
                    save(HELD,held)
                    marked+=1
                    slow+=1
                    note(f'{current} Download unavailable. Awaiting approval')
                else:
                    failed(current,exc)
                    if not network:traceback.print_exc()
                continue
            # A completed batch is never retried for a catalogue refresh failure.
            try:
                if ARCHIVE.exists() and not MANUAL:
                    state('follow',current,'Checking cached detections from earlier exposures')
                    try:
                        ranking.revisit(check,lambda k,n:state('follow',current,f'Rechecking {k} · {n} candidate tracks'))
                    except Pause:raise
                    except Exception as exc:note(f'Cache check incomplete. Retrying next run · {exc}')
                arc=ARCS.stat().st_mtime_ns if ARCS.exists() else 0
                if (not MANUAL and ARCHIVE.exists() and arc==last_arc and finished%4 and todo):
                    import coverage_plan
                    coverage_plan.plan(check,lambda msg:state('discover',detail=msg))
                if not MANUAL and (arc!=last_arc or ((finished%4==0 or not todo) and (not limit or finished<limit))):
                    discover(False)
                    benchmark()
                    base=queue()
                    last_arc=arc
                state('discover',detail='Updating matches using exposure times and observing sites')
                jobs=schedule(base,refresh=True)
                if not MANUAL:
                    # Refresh predictions immediately when new tracks appear in the results.
                    scheduled={item[1] for item in todo}
                    for k,group in jobs.items():
                        if k in held or (RESULT/(k+'.summary.json')).exists():continue
                        if k not in admitted:
                            # Bound a round even when discovery generates new blind
                            # fields faster than they can be processed.
                            if additions>=NEW_RECOVERIES or strategy.lane(k)!='track':continue
                            admitted.add(k)
                            additions+=1
                        if k in skipped and priority_reason(k,group,jobs):
                            skipped.pop(k)
                            slow-=1
                            attempted.discard(k)
                            if k not in scheduled:todo.append((0,k,group,0))
                        elif k not in attempted and k not in scheduled and (k not in deferred or not health.blocked(k,group,threshold(k))):
                            todo.append((0,k,group,0))
                    # Obsolete candidate windows may disappear after a refit.
                    # Count these explicitly rather than claiming completion.
                    vanished=scheduled-jobs.keys()
                    if vanished:
                        deferred.update(vanished)
                        note(f'After the prediction update {len(vanished)} groups no longer apply. Deferred')
                        health.dirty=True
                    order={k:i for i,k in enumerate(jobs)}
                    todo=[(d,k,jobs[k],a) for d,k,_,a in todo if k in jobs]
                    todo.sort(key=lambda x:(x[0],order[x[1]]))
                    if health.down or health.bench:health.dirty=True
                    if profile and 'rates' not in profile:
                        outstanding=[(0,k,v,0) for k,v in jobs.items() if k not in held and not (RESULT/(k+'.summary.json')).exists()]
                        preflight.plan(profile,health,outstanding,threshold)
            except (Pause,DiskLimit):raise
            except Exception as exc:
                note(f'{current} Completed. Index update failed. Continuing with current plan · {exc}')
                traceback.print_exc()
        check()
        update_counts()
        if health.dirty:health.publish()
        outstanding=storage.active()
        if capacity_blocked:
            STOP.touch()
            detail=f'Completed {finished} groups. Partial download limit reached with {len(outstanding)} groups unfinished. Retest to resume or approve a held group.'
            state('blocked',detail=detail,blockedReasons={k:r['speed'] for k,r in skipped.items() if k in outstanding})
            note('Paused to protect files · '+detail)
            return
        detail=f'Completed {finished} groups. Slow or unavailable groups · {slow}. Awaiting approval · {marked}'
        if conflicts:
            deferred.update(conflicts)
            health.deferred.update(conflicts)
            health.publish()
            update_counts()
        if deferred:detail+=f'. Deferred {len(deferred)} groups. Retesting next run'
        if failures:detail+=f'. Failed groups · {len(failures)}. See the run log.'
        if slow or failures or deferred:STOP.touch()
        state('partial' if failures else 'slow' if slow or deferred else 'done',detail=detail)
        note(detail)
    except Pause:
        state('paused',current,'Progress saved')
        note('Paused. Kept complete images, partial downloads and processed CCD tiles')
    except DiskLimit:
        state('disk',current,'Low disk space. Keep at least 15 GiB free.')
        note('Low disk space. Paused automatically')
    except Exception as exc:
        state('failed',current,str(exc))
        note(f'Run interrupted, {exc}')
        traceback.print_exc()
    finally:
        if hsc_pending:
            why='Group limit reached' if limit and finished>=limit else 'Run stopped before download or some groups remain incomplete'
            hsc_status('deferred','Selected, '+why+', No new images requested. Select again next run.')

if __name__=='__main__':
    with (WORK/'engine.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        FLOOR=load(POLICY,{}).get('floor',64)
        if FLOOR not in FLOORS:raise ValueError('Invalid priority speed threshold')
        MINIMUM=float(sys.argv[2]) if len(sys.argv)>2 else 1
        if MINIMUM not in SPEEDS:raise ValueError('Invalid minimum speed')
        MANUAL=sys.argv[4] if len(sys.argv)>4 and sys.argv[3]=='manual' else ''
        if len(sys.argv)>3 and sys.argv[3]=='manual' and not MANUAL:raise ValueError('No group selected')
        once=len(sys.argv)>3 and sys.argv[3]=='start' and os.environ.pop('CHRONOS_HSC_ONCE','')=='1'
        run(int(sys.argv[1]),len(sys.argv)>3 and sys.argv[3]=='probe',hsc=once)
