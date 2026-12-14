"""Fixed-domain perturbation experiments using the archived SSA solver."""
from pathlib import Path
import numpy as np,csv,time
from kernel import SSA
R=Path(__file__).resolve().parents[1];I=R/'input';O=R/'results';O.mkdir(exist_ok=True)
def run(cut):
    start=time.monotonic()
    q=dict(np.load(I/f'section{cut}.npz'));q.update(thickness=q['H0'],surface=q['S0'])
    m=SSA(q);m.fi=fi=np.flatnonzero(~q['fixed'].ravel())
    f,k,B=m.parts('archive');u=q['base']
    z=u.ravel()[m.ie];w=(m.K@z[:,:,None])[:,:,0];J=np.sum(z*w,1)+1.e-6
    stress=(k*J**(-1/3))[:,None]*w+(B@z[:,:,None])[:,:,0]
    g=np.bincount(m.ie.ravel(),stress.ravel(),2*m.n)-f
    edge=np.zeros_like(u,bool);edge[q['free_edge']]=True
    load=np.where(edge.ravel(),g,0.)
    assert np.linalg.norm((g-load)[fi])/np.linalg.norm(f[fi])<5.e-8
    f+=load
    tx,ty=.994441098793826,.1052943542158275
    x,y=(q['X']-[306000.,-2579000.]).T
    s=tx*x+ty*y;n=tx*y-ty*x
    F=q['force'];assert np.all(F[:,1::2]==0)
    np.testing.assert_allclose(F.sum(),q['edges_h'].sum()*5.*1e4,rtol=1e-10)
    centers=F[:,::2]@n/F.sum(1)
    settings=[('base',0,0)]+[(a,b,h)for a in ('front','bed')for b in (10,40)for h in (-1800,-900,0,900,1800,9999)]
    rows=[];fields=[];prev=q['N'].copy()
    for idx,(name,amp,off) in enumerate(settings):
        delta=np.zeros_like(f);drag=B;peak=0.
        if name=='front':
            kernel=np.exp(-.5*((centers-off)/700)**2) if off!=9999 else np.ones(18)
            a=kernel@F
            delta=a*F.sum()/a.sum()*amp/10.
            peak=kernel.max()*amp*F.sum()/a.sum()
        if name=='bed':
            kernel=np.exp(-.5*((n-off)/700)**2-.5*((s-1600)/1000)**2) if off!=9999 else np.ones(m.n)
            q['N']=prev*(1-amp/100*kernel);drag=m.parts('archive')[2];q['N']=prev
            peak=amp*kernel.max()
        sol,it,res=m.solve(u,(f+delta,k,drag))
        assert res<1.e-8 and np.isfinite(sol).all()
        if not idx:assert np.max(abs(sol-u))<.001
        fields.append((sol-u)/365)
        rows.append([cut,idx,name,off,amp,peak,it,res,np.max(abs(sol-u))/365])
        if idx%12==0:print(cut,idx,round(time.monotonic()-start,2),flush=True)
    np.savez_compressed(O/f'field{cut}.npz',du=np.stack(fields))
    return rows
if __name__=='__main__':
    rows=[]
    for cut in (309000,308750,308500,308250):rows.extend(run(cut))
    with (O/'mechanics.csv').open('w',newline='')as fh:
        out=csv.writer(fh);out.writerow('cut idx type offset amplitude peak iterations residual maxdu'.split());out.writerows(rows)
