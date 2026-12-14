from measure import *
from fit import solve,Transformer,lru_cache
h=load('season_scenes').set_index('idx')
t=axes.loc['H']
@lru_cache(18)
def image(i):
    with np.load(I/'summer'/f'{i}.npz')as z:
        p=h.loc[i]
        return z['dn'].astype('f'),p.x0+int(z['x'])*10,p.y0-int(z['y'])*10
def observe(i,j,direction,source=image):
    a,u,v=source(i);b,U,V=source(j)
    r=h.loc[i];s=h.loc[j]
    assert (u,v)==(U,V) and r.epsg==s.epsg
    dt=(s.time-r.time).total_seconds()/86400
    isview=direction=='view';assert (0<dt<.1)if isview else (abs(abs(dt)-10)<.01)
    g=grid('H',1600)
    fw=Transformer.from_crs(3413,int(r.epsg),always_xy=True)
    back=Transformer.from_crs(int(r.epsg),3413,always_xy=True)
    x,y=fw.transform(g.x.to_numpy(),g.y.to_numpy())
    c=np.c_[(x-u)/10-.5,(v-y)/10-.5]
    def go(origin,mid):
        loc=np.rint(origin).astype(int)
        fit=solve(a,b,loc,10,2 if isview else abs(dt))
        shift=fit['d'][:,2]
        col=u+(loc[:,0]+.5)*10;row=v-(loc[:,1]+.5)*10
        x,y=back.transform(col,row)
        x2,y2=back.transform(col+shift[:,0]*10,row-shift[:,1]*10)
        z=g.copy()
        z['cx']=(x+x2)/2 if mid else x;z['cy']=(y+y2)/2 if mid else y
        z['du'],z['dv']=rotate(t,(x2-x)/(1 if isview else dt),(y2-y)/(1 if isview else dt))
        ss,nn=rotate(t,z.cx-t.x,z.cy-t.y)
        z['ss']=ss-1600;z['nn']=nn;z['valid']=fit['ok']
        z['offset']=np.hypot(z.ss-z.ds,z.nn-z.dn)
        return z,shift
    q,w=go(c,False)
    if isview:return q
    z,_=go(c-w/2,True)
    z['valid']&=q.valid&(z.offset<=15)
    return q,z
def run():
    days=pd.date_range('2026-06-16',periods=7,freq='10D')
    d={}
    for orbit,sc in [('R096','S2B'),('R139','S2A')]:
        u=h[(h.orbit==orbit)&h.key.str.startswith(sc)&h.day.isin(days.strftime('%Y-%m-%d'))].sort_values('time')
        assert len(u)==7
        d[orbit]=u.index.values
    rows=[];points=[];near=[];same=[observe(i,j,'view')for i,j in zip(d['R096'],d['R139'])]
    for r in ['R096','R139','view']:
        bag={}
        for seg in range(6):
            if r=='view':
                a,b=same[seg:seg+2]
                bag['angles',seg]=a.assign(du=(b.du-a.du)/10,dv=(b.dv-a.dv)/10,valid=a.valid&b.valid)
            else:
                i,j=d[r][seg:seg+2]
                bag['start',seg],bag['mid_f',seg]=observe(i,j,'forward')
                bag['end',seg],bag['mid_b',seg]=observe(j,i,'reverse')
        for method in sorted({k for k,_ in bag}):
            ss=[bag[method,k] for k in range(6)]
            ok=np.logical_and.reduce([t.valid.values for t in ss])
            for seg,g in enumerate(ss):
                attr=dict(orbit=r,method=method,seg=seg+1,start=days[seg].date(),end=days[seg+1].date())
                sub=g.assign(valid=ok);result=metrics(sub)
                rows.append(dict(**attr,**result))
                points.append(g.assign(**attr,allpass=ok))
                for ds in [-200,0,200]:
                    for dn in [-200,0,200]:
                        z=sub.assign(ds=sub.ds-ds,dn=sub.dn-dn,ss=sub.ss-ds,nn=sub.nn-dn)
                        near.append(dict(**attr,dx=ds,dy=dn,**metrics(z)))
    save(rows,'timing');save(pd.concat(points,ignore_index=True),'paths')
    ns=pd.DataFrame(near);save(ns,'neighbour')
    diff=[]
    for key,q in ns.groupby(['orbit','method','dx','dy']):
        p=q.set_index('seg');rec=dict(zip(['orbit','method','dx','dy'],key))
        for i,j in [(2,4),(4,5),(5,6),(2,5),(2,6),(1,4),(1,6)]:
            a=p.loc[i];b=p.loc[j]
            diff.append(dict(**rec,i=i,j=j,passed=a.passed and b.passed,n=a.n,**{k:b[k]-a[k]for k in ['a','b','S','W','div','ex','ey','u','v']}))
    save(diff,'interval')
if __name__=='__main__':run()
