from measure import *
from functools import lru_cache
pos=load('positions')
epoch=load('epochs').set_index('layer')
@lru_cache(2)
def data(site):
    return dict(np.load(I/f'{site}.npz'))
@lru_cache(25)
def gate(site,s):
    q=data(site)
    xx,yy=q['x'],q['y'];g=grid(site,s);t=axes.loc[site]
    a=np.rint((g.x-xx[0])/200).astype(int);b=np.rint((yy[0]-g.y)/200).astype(int)
    assert min(a.min(),b.min())>=0 and max(a.max(),b.max())<64
    g['cx']=xx[a];g['cy']=yy[b];g['cell']=a+b*64
    ss,nn=rotate(t,g.cx-t.x,g.cy-t.y)
    g['ss']=ss-s;g['nn']=nn
    vv={}
    for k in ('vx','vy','speed','vx_error','vy_error'):
        vv[k]=q[k][:,b,a].astype(float)/365.25
    vv['u'],vv['v']=rotate(t,vv['vx'],vv['vy'])
    vv['good']=(vv['speed']>0)&(vv['speed']<20000/365.25)&(np.hypot(vv['vx'],vv['vy'])<20000/365.25)
    return g,vv
def segment(site,s,i,j):
    g,v=gate(site,s);z=g.copy();t=axes.loc[site]
    l,r=np.searchsorted(data(site)['id'],[i,j])
    assert (data(site)['id'][[l,r]]==[i,j]).all()
    z['du']=v['u'][r]-v['u'][l];z['dv']=v['v'][r]-v['v'][l]
    z['u0']=v['u'][l];z['v0']=v['v'][l]
    z['valid']=v['good'][l]&v['good'][r]
    for k in 'xy':
        e=v['v'+k+'_error']
        z['sd'+k]=np.where((e[l]>0)&(e[r]>0),np.hypot(e[l],e[r]),np.nan)
    z.loc[~z.valid,['du','dv','u0','v0']]=np.nan
    return z
def err(z,site,h):
    # Linear propagation benchmark only. Spatial and temporal independence not established.
    g=z[z.valid&(z.ds.abs()<=h)&(z.dn.abs()<=h)].drop_duplicates(['cx','cy'])
    if not np.isfinite(g[['sdx','sdy']]).all().all():return {}
    m=np.linalg.pinv(np.c_[np.ones(len(g)),g.ss,g.nn])*365.25;t=axes.loc[site]
    a=np.stack([m[2]*t.tx,m[2]*t.ty]);b=np.stack([-m[1]*t.ty,m[1]*t.tx])
    std=g[['sdx','sdy']].to_numpy().T
    return {'diag'+name:np.linalg.norm(x*std)for name,x in zip(['A','B','S','W'],[a,b,(a+b)*.5,(b-a)*.5])}
def front(site,s,first,last):
    g=pos[pos.site==site];mid=g[(g.date>=first)&(g.date<=last)]
    def near(k):
        f=(g.date-k).abs().dt.days
        return g.loc[f.idxmin()].pos if f.min()<=12 else np.nan
    gap=pd.Series([first,*mid.date,last]).diff().dt.days.max()
    margin=mid.pos.min()-s
    return dict(frontgap=gap,margin_m=margin,whole=near(first)-near(last),
         secure=bool(len(mid)>=2 and gap<=21 and margin>=800 and min((mid.date-first).dt.days)<=12 and min((last-mid.date).dt.days)<=12))
def main():
    rows=[];pts=[]
    for lab,r in plan.iterrows():
        t0=pd.Timestamp(r.t0);t1=pd.Timestamp(r.t1)
        for name in ('PROMICE','MEaSUREs_monthly'):
            e=epoch[(epoch['product']==name)&epoch.index.isin(data(r.site)['id'])]
            aa=e[e.end<t0];bb=e[e.begin>t1]
            if not len(aa) or not len(bb):continue
            a=aa.iloc[-1];b=bb.iloc[0]
            if (t0-a.end).days>36 or (b.begin-t1).days>36:continue
            lag=(b.time-a.time).total_seconds()/86400
            def one(i,j,kind):
                f=e.loc[i];l=e.loc[j];y=segment(r.site,r.s,i,j)
                k=dict(label=lab,source=name,kind=kind,first=i,last=j,start=f.begin.date(),left=f.end.date(),right=l.begin.date(),end=l.end.date())
                pp=front(r.site,r.s,f.begin,l.end)
                if kind=='main':pts.append(y.assign(**k))
                for h in [400,600]:
                    z=metrics(y,h)
                    if z['passed']:z.update(err(y,r.site,h))
                    rows.append(dict(**k,**pp,**z))
            one(a.name,b.name,'main')
            if name!='PROMICE':continue
            for i,j in [(aa.index[-2],b.name),(a.name,bb.index[1] if len(bb)>1 else None),(a.name,e.index[e.index.get_loc(b.name)-1]),(e.index[e.index.get_loc(a.name)+1],b.name)]:
                if j is not None and e.loc[i].end<e.loc[j].begin:one(i,j,'shift')
            for i,f in e.iterrows():
                if f.begin.year<2022:continue
                cand=e[(e.time-f.time-pd.Timedelta(days=lag)).abs()<pd.Timedelta('5D')]
                for j,l in cand.iterrows():
                    if not (l.end<a.begin or f.begin>b.end):continue
                    if abs(((f.time+(l.time-f.time)/2).dayofyear - (a.time+(b.time-a.time)/2).dayofyear))>50:continue
                    one(i,j,'reference')
    save(rows,'radar');save(pd.concat(pts,ignore_index=True),'radar_points')
if __name__=='__main__':main()
