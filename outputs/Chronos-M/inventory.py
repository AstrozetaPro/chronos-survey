"""Local exposure, footprint, provenance, and lifecycle ledger. No pixel data in SQLite."""
from common import *
import sqlite3,contextlib,warnings
from collections import defaultdict
DB=DATA/'exposures.sqlite3'
DDL="""
CREATE TABLE IF NOT EXISTS product(
 id TEXT PRIMARY KEY, observation TEXT NOT NULL, survey TEXT, site TEXT, mjd REAL, band TEXT,
 seconds REAL, footprint TEXT, lim REAL, seeing REAL, urls TEXT, origin TEXT, location TEXT,
 processed INTEGER DEFAULT 0, verified INTEGER DEFAULT 0, downloaded INTEGER DEFAULT 0,
 last_speed REAL, last_access TEXT, instrument TEXT);
CREATE INDEX IF NOT EXISTS obs ON product(observation);
CREATE INDEX IF NOT EXISTS times ON product(mjd);
CREATE VIRTUAL TABLE IF NOT EXISTS sky USING rtree(row_id,west,east,south,north);
CREATE TABLE IF NOT EXISTS evidence(
 id TEXT, target TEXT, generation INTEGER, status TEXT, source TEXT, created TEXT,
 PRIMARY KEY(id,target,generation,source));
CREATE INDEX IF NOT EXISTS tgt ON evidence(target);
CREATE TABLE IF NOT EXISTS events(id TEXT, at TEXT, event TEXT, value REAL, detail TEXT);
CREATE TABLE IF NOT EXISTS files(id TEXT PRIMARY KEY, batch TEXT,path TEXT,dev INTEGER,inode INTEGER,
 size INTEGER,modified INTEGER,state TEXT,reason TEXT);
CREATE TABLE IF NOT EXISTS batches(batch TEXT PRIMARY KEY, data TEXT, state TEXT, updated TEXT);
CREATE TABLE IF NOT EXISTS meta(key TEXT PRIMARY KEY,value TEXT);
CREATE TABLE IF NOT EXISTS tiles(provider TEXT,ra REAL,dec REAL,lo INTEGER,hi INTEGER,
 target TEXT,revision INTEGER,rank INTEGER,tries INTEGER DEFAULT 0,done INTEGER DEFAULT 0,
 PRIMARY KEY(provider,ra,dec,lo,hi,target,revision));
CREATE INDEX IF NOT EXISTS pending ON tiles(done,tries,rank);
CREATE TABLE IF NOT EXISTS plans(target TEXT PRIMARY KEY,signature TEXT);
"""
@contextlib.contextmanager
def db():
    conn=sqlite3.connect(DB,timeout=20)
    try:
        if not conn.execute("select 1 from sqlite_master where name='plans'").fetchone():
            conn.executescript(DDL)
        with conn:yield conn
    finally:conn.close()

def put(c,e,obs,survey,site,t,b,seconds,poly,lim,seeing,urls,origin,location='',instrument=''):
    c.execute("""insert into product(id,observation,survey,site,mjd,band,seconds,footprint,lim,seeing,urls,origin,location,instrument)
    values(?,?,?,?,?,?,?,?,?,?,?,?,?,?) on conflict(id) do update set
    urls=excluded.urls,footprint=excluded.footprint,lim=coalesce(excluded.lim,lim),seeing=coalesce(excluded.seeing,seeing),
    instrument=excluded.instrument,location=coalesce(nullif(excluded.location,''),location)""",
    (str(e),obs,survey,site,t,b,seconds,json.dumps(poly),lim or None,seeing or None,json.dumps(urls),origin,location,instrument or survey))
    if poly:
        x,y=zip(*poly)
        x=[x[0]+((v-x[0]+180)%360-180) for v in x]
        if all(map(math.isfinite,[*x,*y])):
            c.execute('insert or replace into sky select rowid,?,?,?,? from product where id=?',
                      (min(x),max(x),min(y),max(y),str(e)))
def audit(c,e,target,generation,status,src):
    c.execute('insert or replace into evidence values(?,?,?,?,?,?)',(str(e),target,generation,status,src,now()))

def sync(rows):
    from transport import routes
    from discovery import rect
    sig=str([len(rows),*[p.stat().st_mtime_ns if p.exists() else 0 for p in
             (ARCHIVE,SEEDS,DATA/'ztf792-all.json',ROOT/'inventory.py')]])
    with db() as c:
        if c.execute("select value from meta where key='synced'").fetchone()==(sig,):return
        existing={i for (i,) in c.execute("select id from product where origin='catalog'")}
        for e,(tm,b,sec,poly) in rows.items():
            if str(e) in existing:
                if external(e) and product(e).get('survey'):
                    c.execute('update product set survey=? where id=?',(product(e)['survey'],e))
                if external(e) and product(e).get('alternates'):
                    c.execute('update product set urls=? where id=?',(json.dumps(routes(e)),e))
                continue
            r=product(e) if external(e) else {}
            name=r.get('name','ZTF 792' if ztf(e) else 'CFHT D1')
            if not poly:poly=rect(ZCENTER,.54)
            put(c,e,physical(e),r.get('survey') or name,station(e),tm,b,sec,poly,r.get('limit'),r.get('seeing'),routes(e),'catalog',
                instrument='MegaCam' if name.startswith('CFHT') else name)
            if r.get('local_only') and path_for(e).is_file():
                c.execute('update product set location=?,downloaded=1,verified=1 where id=?',(str(path_for(e).relative_to(ROOT.parent)),e))
        for g in load(ROOT/'dashboard.json',{}).get('batches',[]):
            for e in g['ids']:
                c.execute('update product set processed=1,downloaded=1,verified=1 where id=?',(str(e),))
                if path_for(e).is_file():
                    c.execute('update product set location=? where id=?',(str(path_for(e).relative_to(ROOT.parent)),str(e)))
        c.execute("insert or replace into meta values('synced',?)",(sig,))

def previous(matches,tracks):
    import numpy as np
    import priority
    names={t['id']:t.get('generation',0) for t in tracks}
    excluded=[]
    with db() as c:
        old=defaultdict(list)
        for obs,name,gen,status,poly,path in c.execute("""select observation,target,generation,status,footprint,location
            from evidence join product using(id) where status in ('masked','measured','no_nearby_peak','positional_lead')"""):
            old[obs,name,gen].append((json.loads(poly),path,status))
        for e,byname in list(matches.items()):
            for name,r in list(byname.items()):
                if 'bounds' not in r:continue
                (x,y),(u,v)=r['bounds']
                points=np.array([[x,y],[u,v],[x,v],[u,y]])
                for poly,path,status in old[physical(e),name,names.get(name,0)]:
                    if poly and priority.inside(points,poly).all():
                        excluded.append((str(e),name,path,status))
                        del byname[name]
                        break
            if not byname:del matches[e]
        c.execute("delete from evidence where source='forecast'")
        for e,links in matches.items():
            for name in links:audit(c,e,name,names.get(name,0),'possible','forecast')
    save(WORK/'duplicate-matches.json',excluded)
    return len(excluded)

def find(ra,dec,start,end,width=.05):
    with db() as c:
        hits={}
        for a in (ra,ra-360,ra+360):
            for row in c.execute("""select p.id,observation,survey,site,mjd,band,seconds,lim,seeing,location,processed,verified,urls,footprint
                from sky join product p on p.rowid=sky.row_id where west<=? and east>=? and south<=? and north>=? and mjd between ? and ?""",
                (a+width,a-width,dec+width,dec-width,start,end)):
                hits[row[0]]=row
        return sorted(hits.values(),key=lambda r:r[4])

def event(e,kind,value=None,detail=''):
    with db() as c:
        c.execute('insert into events values(?,?,?,?,?)',(str(e),now(),kind,value,detail))
        if kind=='probe':c.execute('update product set last_speed=?,last_access=? where id=?',(value,now(),str(e)))

def stats():
    if not DB.exists():return {}
    with db() as c:
        n,obs,local,done=c.execute("select count(*),count(distinct observation),sum(origin!='catalog'),sum(processed) from product").fetchone()
        total,pending,excluded=c.execute('select count(*),sum(done=0),sum(done=2) from tiles').fetchone()
        size,pinned=c.execute("select sum(case when state='released' then size else 0 end),sum(state='protected') from files").fetchone()
        local_sources=dict(c.execute("select survey,count(*) from product where origin!='catalog' group by survey"))
        return dict(products=n,observations=obs,localSources=local_sources,local=local,processed=done,tiles=total,pending=pending or 0,excluded=excluded or 0,
                    freed=size or 0,protected=pinned or 0,duplicates=len(load(WORK/'duplicate-matches.json',[])))
def lookup(ra,dec,day,span):
    if not (0<=ra<360 and -90<=dec<=90 and 0<=span<=366):raise ValueError()
    t=(datetime.strptime(day,'%Y-%m-%d')-datetime(1858,11,17)).days
    rows=find(ra,dec,t-span,t+span+1-1.e-8,.0)
    import numpy as np
    from priority import inside
    items=[]
    with db() as c:
        for eid,obs,survey,site,tm,band,sec,lim,seeing,loc,done,verified,urls,poly in rows:
            if not inside(np.array([[ra,dec]]),json.loads(poly))[0]:continue
            names=c.execute('select distinct target,status from evidence where id=? limit 8',(eid,)).fetchall()
            utc=(datetime(1858,11,17)+timedelta(days=tm)).strftime('%Y-%m-%d %H:%M:%S')
            items.append(dict(obs=obs,survey=survey,utc=utc,band=band,sec=round(sec or 0,1),lim=lim,
                       local=bool(loc and (ROOT.parent/loc).is_file()),done=done,verified=verified,targets=names,approx=survey=='INT'))
    items.sort(key=lambda r:(not bool(r['targets']),not r['local'],r['utc']))
    return dict(total=len(items),items=items[:100])


if __name__=='__main__':
    import priority
    sync(priority.catalog_rows())
    print(stats())
