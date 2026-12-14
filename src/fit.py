from base import *
from functools import lru_cache
from pyproj import Transformer
from scipy.signal import fftconvolve
from scipy.spatial.distance import cdist
def sample(a,x,y,w):
    q=np.arange(-w,w+1)
    return a[y[:,None,None]+q[None,:,None],x[:,None,None]+q[None,None,:]].astype('f')
def match(a,b,x,y,r,h,allfit=True,radar=False):
    # local means and variances of every candidate window by exact rolling sums
    M=sample(a,x,y,h);Z=sample(b,x,y,h+r)
    def init(q):return q.min((1,2))>0
    good=init(M)&init(Z)
    M-=M.mean((1,2),keepdims=True)
    Z-=Z.mean((1,2),keepdims=True)
    n=2*h+1
    def box(v):
        w=np.pad(v.astype(float).cumsum(1).cumsum(2),((0,0),(1,0),(1,0)))
        return w[:,n:,n:]-w[:,:-n,n:]-w[:,n:,:-n]+w[:,:-n,:-n]
    p=fftconvolve(Z,M[:,::-1,::-1],mode='valid',axes=(1,2))
    ss=box(Z*Z)-box(Z)**2/n**2
    scale=(M**2).sum((1,2))[:,None,None]
    P=p/np.sqrt(np.maximum(1.e-4,ss*scale))
    i=np.arange(len(P));l=2*r+1
    k=np.argmax(P.reshape(len(P),-1),axis=1);u,v=k%l,k//l
    quality=P[i,v,u]
    good&=(quality>=(.25 if radar else .60))&(quality<=1.0002)&(u>0)&(u<2*r)&(v>0)&(v<2*r)&(scale[:,0,0]>1.)
    j=np.arange(l)
    other=((j[None,None,:]-u[:,None,None])**2+(j[None,:,None]-v[:,None,None])**2)>9
    diff=quality-np.max(np.where(other,P,-10),axis=(1,2))
    good&=diff>=(.035 if radar else .05)
    def frac(dx,dy):
        minus=P[i,(v-dy)%l,(u-dx)%l];plus=P[i,(v+dy)%l,(u+dx)%l]
        return .5*(plus-minus)/np.maximum(1.e-9,2*quality-plus-minus)
    mid=np.stack([u-r,v-r],1)
    sep=np.stack([frac(1,0),frac(0,1)],1)
    sep=np.where(good[:,None],sep,0)
    if not allfit:return mid+sep,quality,diff,good
    def read(xx,yy):return P[i,(v+yy)%l,(u+xx)%l]
    xx=2*quality-read(1,0)-read(-1,0);yy=2*quality-read(0,1)-read(0,-1)
    xy=(read(-1,1)+read(1,-1)-read(-1,-1)-read(1,1))/4
    det=xx*yy-xy*xy
    gx=(read(1,0)-read(-1,0))/2;gy=(read(0,1)-read(0,-1))/2
    off=np.stack([yy*gx-xy*gy,xx*gy-xy*gx],1)/np.maximum(1e-10,det[:,None])
    stable=good&(det>1e-10)&(xx>0)&(yy>0)&(abs(off).max(1)<=1.)
    off=np.where(stable[:,None],off,sep)
    sinc=sep.copy()
    ok=good&(u>=5)&(v>=5)&(u<l-5)&(v<l-5)
    ir=i[ok]
    if len(ir):
        Q=sample3(P,ir,u[ok],v[ok])
        sx=np.zeros(len(ir));sy=sx.copy()
        for st in [.25,.0625,.015625,.00390625]:
            def weights(t):
                z=np.clip(t[:,None]+np.arange(-4,5)*st,-1.,1.)
                d=z[:,:,None]-np.arange(-5,6)
                a=np.sinc(d)*np.sinc(d/5)*(abs(d)<5)
                return a/a.sum(axis=2,keepdims=True),z
            hx,numx=weights(sx);hy,numy=weights(sy)
            corr=hy@Q@hx.transpose(0,2,1)
            n=corr.reshape(len(ir),-1).argmax(1)
            yj,xj=n//9,n%9
            sx=numx[np.arange(len(ir)),xj];sy=numy[np.arange(len(ir)),yj]
        sinc[ok]=np.c_[sx,sy]
    return np.stack([sep,off,sinc],axis=1)+mid[:,None,:],mid,quality,diff,good,stable,ok
def sample3(P,i,x,y):
    return P[i[:,None,None],y[:,None,None]+np.arange(-5,6)[None,:,None],x[:,None,None]+np.arange(-5,6)[None,None,:]]
names=['axis','quad','sinc']
def solve(a,b,xy,sc,dt,radar=False):
    x,y=xy.T
    r=int(np.ceil(43*dt/sc)+4);h=int(300/sc)
    low=r+h;hi=len(a)-1-low
    def inside(p):return ((p>=low)&(p<=hi)).all(1)
    fwd,mid,quality,diff,good,quad,sinc=match(a,b,np.clip(x,low,hi),np.clip(y,low,hi),r,h,True,radar)
    rev,revq,revd,revok=match(b,a,*np.clip(xy+mid,low,hi).T,r,h,False,radar)
    dist=np.linalg.norm(fwd[:,0]+rev,axis=1)
    valid=inside(xy)&inside(xy+mid)&good&revok
    pos=xy*sc
    L=cdist(pos,pos)
    near=(L<=600)&(L>0)
    mask=valid&(dist<=min(1.5,30/sc))
    nb=near&mask[None,:]
    velo=fwd[:,0]*sc/dt
    md=np.nanmedian(np.where(nb[:,:,None],velo[None,:,:],np.nan),axis=1)
    ok=mask&(nb.sum(1)>=3)&(np.linalg.norm(velo-md,axis=1)<=4.)
    return dict(d=fwd,mid=mid,ok=ok,valid=valid,quad=quad,sinc=sinc,ncc=quality,reverse=dist,hard=ok&(quality>=.45)&(revq>=.45)&(diff>=.05)&(revd>=.05))
