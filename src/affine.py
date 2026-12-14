"""Null and positive controls. Known midpoint gradient; real textures without evolution."""
from pathcheck import *
from scipy.ndimage import map_coordinates
from itertools import product
def build(i):
    raw,u,v=image(i);r=h.loc[i];dim=len(raw)
    assert dim==420
    fw=Transformer.from_crs(3413,int(r.epsg),always_xy=True)
    back=Transformer.from_crs(int(r.epsg),3413,always_xy=True)
    xy=grid('H',1600)
    x,y=fw.transform(xy.x.values,xy.y.values)
    nominal=np.c_[(x-u)/10-.5,(v-y)/10-.5]
    row,col=np.mgrid[:dim,:dim]
    x,y=back.transform(u+(col.ravel()+.5)*10,v-(row.ravel()+.5)*10)
    B=np.array([[t.tx,-t.ty],[t.ty,t.tx]])
    xc,yc=points(t,1600,0)
    rel=B.T@np.array([x-xc,y-yc])
    def trial(flow):
        uc,vc,ex,ey,a,b=flow
        N=np.array([[ex,a],[b,ey]])*5/365.25
        src=np.linalg.inv(np.eye(2)+N)@((np.eye(2)-N)@rel-10*np.array([uc,vc])[:,None])
        x1,y1=B@src
        j,k=fw.transform(x1+xc,y1+yc)
        co=np.stack([(v-k)/10-.5,(j-u)/10-.5])
        valid=map_coordinates((raw>0).astype('f'),co,order=1,cval=0)>.99999
        values=map_coordinates(raw,co,order=3,cval=0)
        dest=np.where(valid,np.clip(values,1,raw.max()),0).reshape(dim,dim).astype('f')
        def match(a,b,sign):
            origin=np.rint(nominal).astype(int);first=solve(a,b,origin,10,10.)
            take=np.rint(nominal-first['d'][:,2]/2).astype(int)
            fit=solve(a,b,take,10,10.)
            dx,dy=fit['d'][:,2].T
            xx=u+(take[:,0]+.5)*10;yy=v-(take[:,1]+.5)*10
            start=back.transform(xx,yy);stop=back.transform(xx+dx*10,yy-dy*10)
            z=xy.copy()
            z['cx'],z['cy']=(np.array(start)+np.array(stop))*.5
            z['ss'],z['nn']=rotate(t,z.cx-xc,z.cy-yc)
            z['du'],z['dv']=rotate(t,*((np.array(stop)-np.array(start))*sign/10))
            z['valid']=first['ok']&fit['ok']&(np.hypot(z.ss-z.ds,z.nn-z.dn)<=15)
            return z
        return match(raw,dest,1),match(dest,raw,-1)
    return trial
def run():
    tm=read(O/'timing.csv');rows=[];basis=[]
    for orb,ix in [('R096',0),('R139',1)]:
        frames=[[382,391],[400,409],[418,427]]
        base=tm[(tm.orbit==orb)&(tm.method=='mid_f')&tm.seg.isin([2,4,6])][['u','v','ex','ey','a','b']].values
        low,mid,high=base
        samples={}
        for j,(seg,p) in enumerate(zip(frames,[low,mid,high])):
            for k,image_id in enumerate(seg):
                trial=build(image_id+ix)
                samples[j,k,'observed']=trial(p)
                if j==1:
                    for weight in [0.,.25,.5,.75,1.]:
                        target=np.r_[mid[:2],low[2:]*(1-weight)+high[2:]*weight]
                        samples[j,k,str(weight)]=trial(target)
        for group in ('observed','0.0','0.25','0.5','0.75','1.0'):
            for i,j,k in product([0,1],repeat=3):
                for direction in [0,1]:
                    sets=[samples[g,l,group if g==1 else 'observed'][direction]for g,l in enumerate([i,j,k])]
                    ok=np.logical_and.reduce([z.valid.values for z in sets])
                    mm=pd.DataFrame([metrics(z.assign(valid=ok))for z in sets])
                    v=trip('synthetic',orb,group,mm)
                    v.update(direction=direction,texture=str(i)+str(j)+str(k))
                    rows.append(v)
    save(rows,'null')
if __name__=='__main__':run()
