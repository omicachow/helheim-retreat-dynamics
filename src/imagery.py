from measure import *
from fit import solve,Transformer,lru_cache
cat=load('scenes').set_index('idx')
def light(i,mode):
    r=cat.loc[i+(mode=='red')*1000]
    with np.load(I/'tiles'/f'{r.name}.npz') as a:
        u=r.x0+10*int(a['c0']);v=r.y0-10*int(a['r0']);im=a['dn'].astype('f')
    assert im.shape==(720,720)
    if mode=='avg':
        m=im.reshape(360,2,360,2)
        im=np.where(m.min((1,3))>0,m.mean((1,3)),0)
    return im,u,v
@lru_cache(256)
def pair(i,j,mode):
    a,x0,y0=light(i,mode);b,x1,y1=light(j,mode)
    h=cat.loc[i];p=cat.loc[j];sc=20 if mode=='avg' else 10
    assert (x0,y0)==(x1,y1) and h.epsg==p.epsg and h.label==p.label
    r=plan.loc[h.label];t=axes.loc[h.site];g=grid(h.site,r.s)
    fwd=Transformer.from_crs(3413,int(h.epsg),always_xy=True);back=Transformer.from_crs(int(h.epsg),3413,always_xy=True)
    u,v=fwd.transform(g.x.to_numpy(),g.y.to_numpy())
    xy=np.rint(np.c_[(u-x0)/sc-.5,(y0-v)/sc-.5]).astype(int)
    col=x0+(xy[:,0]+.5)*sc;row=y0-(xy[:,1]+.5)*sc
    x,y=back.transform(col,row)
    g['cx']=x;g['cy']=y
    s,n=rotate(t,x-t.x,y-t.y);g['ss']=s-r.s;g['nn']=n
    dt=(p.time-h.time).total_seconds()/86400
    view=dt<.1
    assert 0<dt<.1 or abs(dt-10)<.05
    fit=solve(a,b,xy,sc,2 if view else dt)
    g['valid']=fit['ok'];g['usable']=fit['sinc'];g['ncc']=fit['ncc']
    for idx,meth in [(0,'axis'),(2,'sinc')]:
        dx,dy=fit['d'][:,idx].T*sc
        x2,y2=back.transform(col+dx,row-dy)
        U,V=rotate(t,x2-x,y2-y)
        g['u'+meth]=U/(1 if view else dt);g['v'+meth]=V/(1 if view else dt)
    g['dt']=dt
    return g
def calc(r,mode='nir',how='sinc'):
    g1,g2=pair(r.i,r.j,mode),pair(r.m,r.n,mode)
    assert np.allclose(g1.cx,g2.cx) and np.allclose(g1.cy,g2.cy)
    z=g1[['ds','dn','x','y','cx','cy','ss','nn']].copy()
    z['valid']=g1.valid&g2.valid
    z['fallback']=~(g1.usable&g2.usable)
    for k in ['u','v']:
        z[k+'0']=g1[k+how];z['d'+k]=g2[k+how]-g1[k+how]
    return z
def main():
    test();rows=[];out=[];check=[]
    design=load('design')
    for r in design.itertuples():
        primary=r.priority=='primary'
        for mode,how in ([('nir','sinc'),('red','sinc'),('avg','sinc'),('nir','axis')] if primary else [('nir','sinc')]):
            z=calc(r,mode,how)
            record=dict(case=r.case,label=r.label,orbit=r.orbit,priority=r.priority,mode=mode,method=how)
            rows.append(z.assign(**record))
            for h in [400,600]:
                for angle in ([0,-10,10]if primary else [0]):
                    out.append(dict(**record,**metrics(z,h,angle)))
            if primary and how=='sinc' and mode=='nir':
                for dx in [-200,0,200]:
                    for dy in [-200,0,200]:
                        vz=z.assign(ds=z.ds-dx,dn=z.dn-dy,ss=z.ss-dx,nn=z.nn-dy)
                        check.append(dict(**record,dx=dx,dy=dy,**metrics(vz)))
    for mode in ['nir','avg','red']:
        xx=[pair(i,j,mode) for i,j in [(1415,1416),(1424,1425),(1442,1443),(1451,1452)]]
        z=xx[0][['ds','dn','cx','cy','ss','nn']].copy()
        z['valid']=np.logical_and.reduce([t.valid.to_numpy() for t in xx])
        for k in ['u','v']:
            w=[t[k+'sinc'] for t in xx];z['d'+k]=(w[3]-w[2]-w[1]+w[0])/10
        for h in [400,600]:out.append(dict(case=-1,label='H2026',orbit='BA',priority='view',mode=mode,method='sinc',**metrics(z,h)))
    save(pd.concat(rows,ignore_index=True),'opt_points');save(out,'opt');save(check,'shift')
if __name__=='__main__':main()
