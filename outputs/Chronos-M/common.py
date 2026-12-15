from pathlib import Path
from datetime import datetime, timedelta, timezone
import json
import os
import csv
import re
import math

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
RESULT = ROOT / "results"
WORK = ROOT.parents[1] / "work" / "chronos-m"
for folder in (WORK, RESULT, DATA):
    folder.mkdir(exist_ok=True, parents=True)
LOCAL = {}
SEEDS = ROOT / "seeds" / "ztf792-c01-q1.json"
RESERVE = 15 * 1024**3
SPEEDS = (0.5, 1, 2, 5)
FLOORS=(32,64,128,256)
POLICY=ROOT/'policy.json'
CENTER = (36.49,-4.5)
SCALE = (3588.902401,3600.)
ZCENTER=(218.67,52.41)
ZSCALE=(3600*math.cos(math.radians(ZCENTER[1])),3600.)
HELD=ROOT/'manual-queue.json'

def ztf(exp):
    return isinstance(exp,str) and exp.startswith('ztf_')

def priority_reason(key,ids,jobs):
    from priority import index
    info=index()['groups'].get(key,{})
    return info.get('reason','')

def schedule(jobs,refresh=False):
    from priority import index,build
    info=build(jobs) if refresh else index()
    combined={**jobs,**info['extra']}
    from strategy import ordered
    return ordered(combined)

def now():
    return datetime.now().astimezone().isoformat(timespec='seconds')

def date(mjd):
    return (datetime(1858,11,17,tzinfo=timezone.utc)+timedelta(days=float(mjd))).strftime('%Y-%m-%d')

def load(path, default=None):
    try:
        return json.loads(path.read_text())
    except FileNotFoundError:
        return default

def save(path, obj):
    pending=path.with_name(f".{path.name}.{os.getpid()}.part")
    pending.write_text(json.dumps(obj,ensure_ascii=False,allow_nan=False,indent=2))
    pending.replace(path)

def path_for(exp):
    if external(exp):
        if product(exp).get('local_only'):return DATA/'hsc'/(exp+'.fits')
        return DATA/(exp+('.fits.fz' if chip_count(exp)>1 else '.fits'))
    if ztf(exp):return DATA/(exp+'.fits')
    name=f"{exp}p.full.fits.fz"
    return DATA/name

def source_file(exp,chip):
    return WORK / f"{exp}-{chip:02}.npz"

def queue():
    zjobs=[]
    for entry in load(SEEDS,[]):
        day,band=entry['utc_band'].split('-')
        mjd=(datetime.strptime(day,'%Y%m%d')-datetime(1858,11,17)).days
        ids=entry['ids']
        if band not in ('g','r') or not 6<=len(ids)<=128 or ids!=sorted(set(ids)) or not all(
            re.fullmatch(rf'ztf_{day}\d{{6}}_000792_z{band}_c01_o_q1_sciimg',e) for e in ids):
            raise ValueError('ZTF Invalid manifest')
        zjobs.append((f'{mjd}-{band}-ztf',ids))
    return {**dict(zjobs),**archive()['jobs']}
# Public image inventory. An id refers to one detector product, not an arbitrary URL.
from functools import lru_cache
ARCHIVE=DATA/'archives.json'
ARCS=ROOT/'extended-arcs.json'
PLAN=WORK/'strategy.json'
@lru_cache(maxsize=1)
def _archive(version):
    return load(ARCHIVE,dict(rows={},jobs={},queries={},fields={}))
def archive():
    return _archive(ARCHIVE.stat().st_mtime_ns if ARCHIVE.exists() else 0)
def external(e):
    return isinstance(e,str) and e.startswith('a_')
def product(e):
    return archive()['rows'][e]
def field(e):
    if external(e):return product(e)['field']
    return 'ztf' if ztf(e) else 'd1'
def station(e):
    if external(e):return product(e)['site']
    return 'I41' if ztf(e) else 'T14'
def frame(e):
    if not external(e):return (ZCENTER,ZSCALE) if ztf(e) else (CENTER,SCALE)
    center=archive()['fields'][field(e)]['center']
    return center,(3600*math.cos(math.radians(center[1])),3600.)
def physical(e):
    return product(e)['obs'] if external(e) else str(e)
def label(k):
    return k.split('-')[-1]
def source(key):
    info=archive()['fields'].get(label(key))
    return info['name'] if info else ('ZTF 792' if key.endswith('-ztf') else 'CFHT D1')
def chip_count(exp):
    if external(exp):return product(exp)['chips']
    return 1 if ztf(exp) else 36
def estimate(exp):
    if external(exp):return product(exp)['bytes']
    return 37872000 if ztf(exp) else 375000000
