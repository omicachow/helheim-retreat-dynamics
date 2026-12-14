from base import *
axes=load('axes').set_index('site')
plan=load('plans').set_index('label')
def grid(site,s,dx=0,dy=0):
    a,b=np.mgrid[-600:601:200,-600:601:200].reshape(2,-1)
    x,y=points(axes.loc[site],s+a+dx,b+dy)
    return pd.DataFrame(dict(ds=a,dn=b,x=x,y=y))
def rotate(t,x,y):
    return x*t.tx+y*t.ty,y*t.tx-x*t.ty
def metrics(obs,h=400,angle=0):
    # Fit the plane at actual pixel centres, not at nominal query coordinates.
    u=obs[(obs.ds.abs()<=h)&(obs.dn.abs()<=h)&obs.valid].drop_duplicates(['cx','cy'])
    need={400:15,600:30}[h]
    p=np.deg2rad(angle);cs=np.cos(p);sn=np.sin(p)
    lim=int(h/200-1)*200
    margin=min(int((u[col]*sign>=lim).sum())for col in ['ds','dn']for sign in [-1,1])
    ok=len(u)>=need and margin>=(3 if h==400 else 5) and min(float(np.ptp(u[col].values))for col in ['ds','dn'])>=h*1.5
    counts=dict(span=h*2,n=len(u),margin=margin,passed=ok,angle=angle)
    if not ok:return counts
    # ss, nn are actual offsets from centre in projected metres.
    M=np.stack([np.ones(len(u)),cs*u.ss+sn*u.nn,-sn*u.ss+cs*u.nn],1)
    v=np.stack([cs*u.du+sn*u.dv,-sn*u.du+cs*u.dv],1)
    z,_,rank,_=np.linalg.lstsq(M,v,rcond=None)
    assert rank==3
    err=np.sqrt((((M@z-v)**2).sum(1)).mean())
    (ex,b),(a,ey)=z[1:]*365.25
    shear=(a+b)/2;spin=(b-a)/2;dev=np.hypot(.5*(ex-ey),shear)
    # Plane residual and principal strain-rate change. No spatial independence assumed.
    return dict(**counts,u=z[0,0],v=z[0,1],ex=ex,ey=ey,a=a,b=b,S=shear,W=spin,div=ex+ey,
        dev=dev,ratio=abs(spin)/dev if dev>1.e-10 else np.nan,rms=err)
def save(frame,name):
    pd.DataFrame(frame).to_csv(O/(name+'.csv'),index=False,float_format='%.11g')
def test():
    g=grid('H',1600);g['cx']=g.x;g['cy']=g.y;g['ss']=g.ds;g['nn']=g.dn;g['valid']=True
    for j in [1,-1]:
        g['du']=.8+.3*g.nn/365.25;g['dv']=.1+j*.3*g.ss/365.25
        k=metrics(g)
        np.testing.assert_allclose([k['a'],k['b'],k['S'],k['W']],[.3,j*.3,.15*(1+j),.15*(j-1)],atol=1.e-8)
        for p in [-17,17]:
            z=metrics(g,400,p)
            np.testing.assert_allclose([z['W'],z['dev']],[k['W'],k['dev']],atol=1.e-9)
    assert not metrics(g[g.dn<=0])['passed']
if __name__=='__main__':test()
