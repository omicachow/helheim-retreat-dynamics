"""Known displacement tests with independent real textures and temporal reversal."""
from imagery import *
from scipy.ndimage import map_coordinates
def setup(i):
    t=axes.loc['H'];s=1600
    z=grid('H',s);g=z[(z.ds.abs()<=400)&(z.dn.abs()<=400)].copy()
    h=cat.loc[i];a,u,v=light(i,'nir')
    fwd=Transformer.from_crs(3413,int(h.epsg),always_xy=True)
    back=Transformer.from_crs(int(h.epsg),3413,always_xy=True)
    xx,yy=fwd.transform(g.x.to_numpy(),g.y.to_numpy())
    xy=np.rint(np.c_[(xx-u)/10-.5,(v-yy)/10-.5]).astype(int)
    X=u+(xy[:,0]+.5)*10;Y=v-(xy[:,1]+.5)*10
    g['cx'],g['cy']=back.transform(X,Y)
    g['ss'],g['nn']=rotate(t,g.cx-t.x,g.cy-t.y)
    g['ss']-=s
    def estimate(M,N,direction=1):
        fit=solve(M,N,xy,10,10.)
        dx,dy=fit['d'][:,2].T*10
        x2,y2=back.transform(X+dx,Y-dy)
        z=g.copy();z['du'],z['dv']=rotate(t,direction*(x2-z.cx)/10,direction*(y2-z.cy)/10)
        z['valid']=fit['ok']
        return z
    # Linear basis for prescribed 10-day displacements in EPSG:3413. Independent of the matcher.
    B=np.array([[t.tx,-t.ty],[t.ty,t.tx]])
    x0,y0=points(t,s,0.)
    def images(field):
        U,V,ex,ey,an,bs=field
        M=B@np.array([[ex,an],[bs,ey]])@B.T/365.25
        start=np.linalg.inv(np.eye(2)+M*10)
        rr,cc=np.mgrid[120:600,290:720]
        # Only sample the region needed by the tracker. Check bounds with a day of extra search margin.
        assert min(xy[:,0])>=290+125 and min(xy[:,1])>=120+125 and max(xy[:,0])<=719-125 and max(xy[:,1])<=599-125
        x,y=back.transform(u+(cc.ravel()+.5)*10,v-(rr.ravel()+.5)*10)
        src=start@(np.stack([x-x0,y-y0])-10*(B@np.array([U,V]))[:,None])
        x,y=fwd.transform(src[0]+x0,src[1]+y0)
        co=np.stack([(v-y)/10-.5,(x-u)/10-.5])
        good=map_coordinates((a>0).astype('f'),co,order=1,cval=0)>.99999
        out=map_coordinates(a,co,order=3,cval=0)
        dest=np.zeros_like(a)
        dest[rr,cc]=np.where(good,np.clip(out,1,a.max()),0).reshape(cc.shape)
        return estimate(a,dest)
    return estimate,images
def diff(a,b):
    return metrics(a.assign(du=b.du-a.du,dv=b.dv-a.dv,valid=a.valid&b.valid))
def run():
    rows=[];rev=[]
    for r in read(I/'design.csv').query('priority=="primary"').itertuples():
        fields=[];textures=[]
        for first,last in [(r.i,r.j),(r.m,r.n)]:
            a=pair(first,last,'nir')
            mt=metrics(a.assign(du=a.usinc,dv=a.vsinc))
            fields.append(np.array([mt[k]for k in ('u','v','ex','ey','a','b')]))
            estimate,_=setup(first)
            textures.append((estimate(light(first,'nir')[0],light(last,'nir')[0]),
                 estimate(light(last,'nir')[0],light(first,'nir')[0],-1)))
        for way,d in enumerate(['forward','reverse']):
            for j in range(2):rev.append(dict(orbit=r.orbit,order=d,kind=('before','after')[j],**metrics(textures[j][way])))
            rev.append(dict(orbit=r.orbit,order=d,kind='change',**diff(textures[0][way],textures[1][way])))
        f,g=fields
        pre={}
        for i in [r.i,r.j]:
            _,fn=setup(i);pre[i]=fn(f)
        for k,v in [('same',f),('translation',np.r_[g[:2],f[2:]]),('stretch',np.r_[g[:4],f[4:]]),('full',g)]:
            for j in [r.m,r.n]:
                _,fn=setup(j);after=fn(v)
                for i,before in pre.items():
                    rows.append(dict(orbit=r.orbit,kind=k,i=i,j=j,truth=((v[5]-v[4])-(f[5]-f[4]))/2,**diff(before,after)))
    save(rows,'synthetic');save(rev,'backward')
if __name__=='__main__':run()
