"""Wider, distortion-aware plate fit for CCDs with too few unsaturated detections."""
import numpy as np
from scipy.ndimage import gaussian_filter

def basis(xy):
    x,y=((xy-[1056,2322])/[1056,2322]).T
    return np.c_[np.ones(len(x)),x,y,x*x,x*y,y*y]

def local_fit(image, reference):
    ref=reference[((reference>40)&(reference<np.array(image.shape[::-1])-40)).all(1)]
    iy,ix=np.mgrid[-30:31,-30:31]
    centers=ref.round().astype(int)
    q=image[centers[:,1,None,None]+iy,centers[:,0,None,None]+ix].astype('f4')
    med=np.median(q,axis=(1,2),keepdims=True)
    response=gaussian_filter(np.where(q>0,q-med,0),[0,1.8,1.8])
    j,i=np.unravel_index(response.reshape(len(q),-1).argmax(1),response.shape[1:])
    peaks=centers+np.stack([i-30,j-30],axis=1)
    sy,sx=np.mgrid[-5:6,-5:6]
    z=image[peaks[:,1,None,None]+sy,peaks[:,0,None,None]+sx].astype('f4')
    weight=np.maximum(z-med,0)*np.exp(-(sx*sx+sy*sy)/16)
    weight/=np.maximum(1,weight.sum((1,2)))[:,None,None]
    loc=peaks+np.c_[(weight*sx).sum((1,2)),(weight*sy).sum((1,2))]
    off=ref-loc
    A=basis(loc)
    delta=np.linalg.norm(off-np.median(off,axis=0),axis=1)
    for radius in (15,9,5,3,2,1.6):
        keep=delta<radius
        if keep.sum()<12:raise ValueError(f"only {keep.sum()} reliable Gaia references")
        model=np.linalg.lstsq(A[keep],off[keep],rcond=None)[0]
        delta=np.linalg.norm(off-A@model,axis=1)
    rms=float(np.sqrt(np.mean(delta[keep]**2))*.187)
    # An extrapolating quadratic in a poor field can move its corners arbitrarily.
    corners=np.array([[33,1],[33,4612],[2080,1],[2080,4612]])
    if rms>.25 or np.max(abs(basis(corners)@model))>50:
        raise ValueError(f"unreliable distortion fit {rms:.3f}")
    return model,int(keep.sum()),rms

def relative_fit(exp,chip,w,peaks):
    """Transfer an astrometric solution through common sources on a dithered exposure."""
    from common import WORK,CENTER,SCALE
    from scan import mapping
    from scipy.spatial import cKDTree
    references=[]
    for path in WORK.glob(f'*-{chip:02}.npz'):
        with np.load(path) as file:
            if 'parent' in file and int(file['parent']):continue
            references.append((float(file['rms']),-int(file['gaia']),path))
    for _,_,path in sorted(references):
        with np.load(path) as file:
            other=file['sources'][:1800].astype(float)
            anchor_rms=float(file['rms'])
        targets=w.all_world2pix(other[:,:2]/SCALE+CENTER,0)
        xy=peaks[:1500,:2]
        # Match in detector coordinates before converting to the sky. Dithers
        # leave the optical distortion of the same CCD nearly constant.
        raw=other[:,3:5]
        translation=np.median(raw-targets,axis=0)
        try:
            _,m,_,_=mapping(xy[:450],raw[:550]-translation,900)
        except ValueError:
            continue
        matrix=np.c_[xy,np.ones(len(xy))]
        mapped=matrix@m+translation
        dist,which=cKDTree(raw).query(mapped)
        matched=dist<2
        if matched.sum()<30:continue
        A=basis(xy)
        model=np.linalg.lstsq(A[matched],targets[which[matched]]-xy[matched],rcond=None)[0]
        pred=xy+A@model
        tree=cKDTree(targets)
        for radius in (4,2.5,1.8,1.4):
            dist,j=tree.query(pred)
            good=dist<radius
            if good.sum()<25:break
            model=np.linalg.lstsq(A[good],targets[j[good]]-xy[good],rcond=None)[0]
            pred=xy+A@model
        if good.sum()<25:continue
        rms=np.hypot(np.sqrt(np.mean(dist[good]**2))*.187,anchor_rms)
        if rms<=.25 and np.max(abs(A@model))<1100:
            return model,int(good.sum()),float(rms),int(path.name.split('-')[0])
    raise ValueError("no reliable overlapping reference exposure")
