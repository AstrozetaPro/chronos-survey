"""Conservative, reversible extensions. Never rewrite the original short-arc measurements."""
from common import *
from collections import defaultdict
import numpy as np
from scipy.optimize import least_squares

MU=.0002959122083
def project(params,dt,observer,origin):
    x,v=params[:3],params[3:6]
    D=np.linalg.norm(x-origin)
    z=np.tile(x,(len(dt),1))
    w=np.tile(v,(len(dt),1))
    steps=max(1,math.ceil(max(abs(dt))/.25))
    h=dt[:,None]/steps
    def accel(a):return -MU*a/np.linalg.norm(a,axis=1)[:,None]**3
    for _ in range(steps):
        w+=.5*h*accel(z)
        z+=h*w
        w+=.5*h*accel(z)
    y=z-observer
    y+=w*((D-np.linalg.norm(y,axis=1))/173.1446327)[:,None]
    sky=np.degrees(np.c_[np.arctan2(y[:,1],y[:,0]),np.arcsin(y[:,2]/np.linalg.norm(y,axis=1))])
    sky[:,0]%=360
    return sky

def refit(t,new,seed):
    from priority import stations
    rows=t['observations']+new
    tr=dict(t,observations=rows)
    sites=stations([tr])
    ref=t['ref_mjd']
    origin=sites[rows[0].get('site','T14')][ref]
    p=np.array([sites[o.get('site','T14')][o['mjd']] for o in rows])
    dt=np.array([o['mjd']-ref for o in rows])
    obs=np.array([[o['ra'],o['dec']] for o in rows])
    scale=3600*np.c_[np.cos(np.radians(obs[:,1])),np.ones(len(obs))]
    def residual(params):
        return (((project(params,dt,p,origin)-obs+180)%360-180)*scale).ravel()
    initial=np.array(seed[:6],float)
    def solve(start,omit=False):
        return least_squares(lambda q:residual(q)[:-2] if omit else residual(q),start,loss='soft_l1',
                             f_scale=.35,x_scale='jac',max_nfev=45)
    hold=solve(initial,True)
    if np.linalg.norm(residual(hold.x)[-2:])>1.1:return
    fit=solve(hold.x)
    x=fit.x
    dist=np.linalg.norm(x[:3]-origin)
    errors=np.linalg.norm(residual(x).reshape(-1,2),axis=1)
    rms=np.sqrt(np.mean(errors**2))
    if (not fit.success or not np.all(np.isfinite(x)) or dist<.01 or dist>120 or
        x[3:]@x[3:]>=2*MU/np.linalg.norm(x[:3]) or rms>.55 or max(errors)>1.35):return
    # Retain nearby solutions along the weakly determined dimensions, not just one point.
    states=[[*x,dist]]
    _,s,vt=np.linalg.svd(fit.jac,full_matrices=False)
    for sv,vec in zip(s[-3:],vt[-3:]):
        for f in (-2,-1,-.4,.4,1,2):
            q=x+vec*(f*.38/max(sv,1e-7))
            d=np.linalg.norm(q[:3]-origin)
            if .01<d<120 and q[3:]@q[3:]<2*MU/np.linalg.norm(q[:3]) and np.sqrt(np.mean(residual(q)**2)*2)<.75:
                states.append([*q,d])
    return states,float(rms)

def extend(tracks,seeds,evidence,check):
    saved=load(ARCS,{})
    changes=[]
    proposed={}
    for name,points in evidence.items():
        check()
        t=tracks[name]
        seen={physical(o['exposure']) for o in t['observations'] if 'exposure' in o}
        old=[o['mjd'] for o in t['observations']]
        paths=defaultdict(dict)
        for i,o in points:
            pid=physical(o['exposure'])
            if pid not in seen:paths[i][pid]=o
        possible={}
        for i,found in paths.items():
            rows=sorted(found.values(),key=lambda o:o['mjd'])
            if len(rows)<3 or (rows[-1]['mjd']-rows[0]['mjd'])*1440<8:continue
            if rows[0]['mjd']>=min(old) and rows[-1]['mjd']<=max(old):continue
            xy=np.array([[o['ra'],o['dec']] for o in rows])*[3600*math.cos(math.radians(rows[0]['dec'])),3600]
            xy[:,0]=np.degrees(np.unwrap(np.radians([o['ra'] for o in rows])))*3600*math.cos(math.radians(rows[0]['dec']))
            if np.linalg.norm(xy[-1]-xy[0])<2.5:continue
            if max(o['response'] for o in rows)>5*min(o['response'] for o in rows):continue
            identity=tuple((physical(o['exposure']),round(o['ra'],6),round(o['dec'],6)) for o in rows)
            possible.setdefault(identity,(i,rows))
        if not possible:continue
        # Competing associations of comparable support are reserved for human review.
        choices=sorted(possible.items(),key=lambda x:-len(x[0]))
        best,(i,rows)=choices[0]
        if any(len(alt)>=len(best)-1 and len(set(alt)-set(best))>=2 for alt,_ in choices[1:]):continue
        fit=refit(t,rows,seeds[name][i])
        if not fit:continue
        proposed[name]=(rows,fit,set(best))
    for name,(rows,(states,rms),ids) in proposed.items():
        if any(k!=name and len(ids&item[2])>=2 and tracks[name].get('partner')!=k for k,item in proposed.items()):continue
        old=saved.get(name,dict(generation=0,observations=[],history=[]))
        if old['generation']!=tracks[name].get('generation',0):continue
        history=old['history']+[dict(time=now(),rms=rms,added=[r['exposure'] for r in rows],
                                       previous=old.get('state',[]))]
        saved[name]=dict(generation=old['generation']+1,state=states,observations=old['observations']+rows,
                         history=history,rms=rms,status='provisional')
        changes.append(name)
    if changes:save(ARCS,saved)
    return changes
