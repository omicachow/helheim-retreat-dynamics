from project import *
def run(cut):
    t=axes.loc['H']
    g=grid('H',1600);g=g[(g.ds.abs()<=400)&(g.dn.abs()<=400)].reset_index(drop=True)
    loc=g[['x','y']].to_numpy()
    g['cx']=g.x;g['cy']=g.y;g['ss']=g.ds;g['nn']=g.dn
    q=dict(np.load(I/f'section{cut}.npz'))
    inter=Interpolate(q);field=np.load(O/f'field{cut}.npz')['du']+q['base'][None]/365
    rng=np.array([loc,loc+100])
    # Test coordinates, constant translation and model field indexing in one vectorised call.
    vf=np.stack([q['X'],q['X']+100])
    valid=inter.at(vf,rng)
    inside=np.isfinite(valid[0]).all(1)
    assert inside.sum()>=15
    np.testing.assert_allclose(valid[0][inside],loc[inside],atol=1.e-8,rtol=1.e-10,equal_nan=False)
    np.testing.assert_allclose(valid[0],inter.at(vf[0],loc),atol=1.e-8)
    np.testing.assert_allclose(valid[1],inter.at(vf[1],rng[1]),atol=1.e-8)
    v=[];errs=[]
    for start in range(0,len(field),5):
        sub=field[start:start+5]
        def endpoints(dt):
            result=[]
            for k in [-1,1]:
                z=np.tile(loc,(len(sub),1,1));h=k*dt
                for _ in range(round(5/dt)):
                    z+=h*inter.at(sub,z+h/2*inter.at(sub,z))
                result.append(z)
            return np.stack(result)
        x=endpoints(.5);y=endpoints(.25)
        errs.extend(np.nanmax(np.linalg.norm(y-x,axis=3),axis=(0,2)))
        v.extend((y[1]-y[0])/10)
    v=np.stack(v)
    rows=[];pt=[];meta=read(O/'mechanics.csv')
    common=np.all(np.isfinite(v),axis=(0,2))
    for idx,w in enumerate(v):
        z=g.copy()
        z['valid']=common
        z['du'],z['dv']=rotate(t,*(w-v[0]).T)
        m=meta[(meta.cut==cut)&(meta.idx==idx)].iloc[0].to_dict()
        rows.append(dict(**m,dt_error=errs[idx],**metrics(z)))
        pt.append(z.assign(cut=cut,idx=idx))
    print(cut,int(common.sum()),flush=True)
    return rows,pt
def main():
    rows=[];pt=[]
    for k in [309000,308750,308500,308250]:
        r,p=run(k);rows.extend(r);pt.extend(p)
    save(rows,'centered');save(pd.concat(pt,ignore_index=True),'centered_points')
if __name__=='__main__':main()
