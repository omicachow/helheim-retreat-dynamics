from measure import *
from fit import solve,lru_cache,Transformer
def repeat():
    t=axes.loc['H']
    survey=load('season_scenes').set_index('idx')
    @lru_cache(512)
    def estimates(i,j):
        f=survey.loc[i];q=survey.loc[j];assert q.orbit==f.orbit and q.key[:3]==f.key[:3]
        pix=grid('H',f.s);g=pix[(pix.ds.abs()<=400)&(pix.dn.abs()<=400)].copy()
        with np.load(I/'summer'/f'{i}.npz')as m,np.load(I/'summer'/f'{j}.npz')as n:
            assert m['x']==n['x'] and m['y']==n['y'] and f.x0==q.x0 and f.y0==q.y0 and f.epsg==q.epsg
            a=m['dn'].astype('f');b=n['dn'].astype('f')
            x0=f.x0+int(m['x'])*10;y0=f.y0-int(m['y'])*10
        fw=Transformer.from_crs(3413,int(f.epsg),always_xy=True);back=Transformer.from_crs(int(f.epsg),3413,always_xy=True)
        u,v=fw.transform(g.x.to_numpy(),g.y.to_numpy());ij=np.rint(np.c_[(u-x0)/10-.5,(y0-v)/10-.5]).astype(int)
        col=x0+(ij[:,0]+.5)*10;row=y0-(ij[:,1]+.5)*10
        x,y=back.transform(col,row);g['cx']=x;g['cy']=y
        ss,nn=rotate(t,x-t.x,y-t.y);g['ss']=ss-f.s;g['nn']=nn
        dt=(q.time-f.time).total_seconds()/86400
        fit=solve(a,b,ij,10,dt)
        dx,dy=fit['d'][:,2].T*10
        x2,y2=back.transform(col+dx,row-dy)
        g['du'],g['dv']=rotate(t,(x2-x)/dt,(y2-y)/dt)
        g['valid']=fit['ok'];g['ncc']=fit['ncc']
        return g
    rows=[];sol=[]
    for r in read(I/'runs.csv').itertuples(index=False):
        a,b=estimates(r.i,r.j),estimates(r.m,r.n)
        g=a.assign(valid=a.valid&b.valid,du=b.du-a.du,dv=b.dv-a.dv)
        m=metrics(g)
        first=metrics(a.assign(valid=g.valid));last=metrics(b.assign(valid=g.valid))
        if m['passed']:
            assert np.isclose(m['W'],last['W']-first['W'])
            m.update(W0=first['W'],W1=last['W'],u0=first['u'],u1=last['u'],ncc=np.median(np.minimum(a.ncc[g.valid],b.ncc[g.valid])))
        rec=r._asdict();rec['station_gap']=rec.pop('margin');rec['photo_n']=rec.pop('n')
        rows.append(dict(**rec,**m))
    rr=read(I/'runs.csv')
    IDs=set(zip(rr.i,rr.j))|set(zip(rr.m,rr.n))
    for i,j in sorted(IDs):sol.append(estimates(i,j).assign(i=i,j=j))
    save(rows,'history');save(pd.concat(sol,ignore_index=True),'history_grid')
    h=pd.DataFrame(rows);z=read(O/'opt.csv')
    for name,row in h[(h.start=='2026-06-26')&(h.dt==30)].iterrows():
        p=z[(z.priority=='primary')&(z['mode']=='nir')&(z.angle==0)&(z.span==800)&(z.method=='sinc')&(z.orbit==row.orbit)].iloc[0]
        assert p.n==row.n==25
        assert abs(p.W-row.W)<.002
    print('Runs',len(h),'pairs',len(IDs),'valid',h.passed.sum())
if __name__=='__main__':repeat()
