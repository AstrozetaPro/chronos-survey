"""Resumable chip extraction shared by the initial batch and the desktop controller."""
import os
from concurrent.futures import ProcessPoolExecutor, wait, FIRST_COMPLETED
from multiprocessing import get_context
from common import WORK, LOCAL,source_file,save,now,chip_count,ztf,external

def process_one(task):
    if external(task[0]):
        from imaging import extract
        return extract(*task)
    if ztf(task[0]):
        from ztf import detect_ztf
        return detect_ztf(*task)
    from detect import detect
    return detect(*task)

def prepare(ids,report,stop,workers=4):
    todo=[(exp,chip) for exp in ids for chip in range(chip_count(exp)) if not source_file(exp,chip).exists()]
    errors={}
    with ProcessPoolExecutor(workers,mp_context=get_context("spawn")) as pool:
        pending={}
        jobs=iter(todo)
        while True:
            while len(pending)<workers and not stop():
                task=next(jobs,None)
                if task is None:break
                pending[pool.submit(process_one,task)]=task
            if not pending:break
            ready,_=wait(pending,return_when=FIRST_COMPLETED)
            for future in ready:
                exp,chip=pending.pop(future)
                try:
                    future.result()
                except Exception as exc:
                    errors[f'{exp}-{chip:02}']=str(exc)
                report(exp,chip,errors)
    return errors

if __name__=='__main__':
    ids=sum(LOCAL.values(),[])
    def report(exp,chip,errors):
        save(WORK/'preflight.json',dict(last=f'{exp}-{chip:02}',errors=errors,updated=now()))
    prepare(ids,report,lambda:False)
