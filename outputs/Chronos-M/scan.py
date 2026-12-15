import numpy as np
from scipy.spatial import cKDTree

def mapping(a,b,limit,seed=None):
 off=(b[:,None,:]-a[None,:,:]).reshape(-1,2)
 off=off[(abs(off)<limit).all(1)]
 if len(off)<4:raise ValueError('no shift')
 counts=cKDTree(off).query_ball_point(off,4,return_length=True)
 p=a+(off[counts.argmax()] if seed is None else seed)
 tree=cKDTree(b)
 A=np.c_[a,np.ones(len(a))]
 for tol in ([20,12,8] if seed is not None else [])+[7,4,2.6,1.8,1.5]:
  dist,j=tree.query(p);ok=dist<tol
  if ok.sum()<6:raise ValueError('few reference stars')
  mat=np.linalg.lstsq(A[ok],b[j[ok]],rcond=None)[0];p=A@mat
 return p,mat,ok.sum(),np.sqrt(np.mean(np.sum((p[ok]-b[j[ok]])**2,axis=1)))
