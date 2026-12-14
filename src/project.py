from measure import *
from scipy.spatial import cKDTree
class Interpolate:
    """Barycentric interpolation using original elements only, no extrapolation."""
    def __init__(self,q):
        self.e=q['E'];x=q['X'][self.e]
        center=x.mean(1);self.tree=cKDTree(center)
        self.origin=x[:,0];self.rev=np.linalg.inv(x[:,1:]-x[:,:1])
        self.r=np.linalg.norm(x-center[:,None,:],axis=2).max()+1.e-5
    def at(self,f,y):
        initial=y.shape;p=y.reshape(-1,2)
        ind=np.flatnonzero(np.isfinite(p).all(1))
        near=self.tree.query_ball_point(p[ind],self.r)
        result=np.full_like(p,np.nan)
        if len(ind)==0:return result.reshape(initial)
        i=np.repeat(ind,np.array([len(h)for h in near]));j=np.concatenate(near).astype(int)
        z=np.einsum('ik,ikj->ij',p[i]-self.origin[j],self.rev[j])
        w=np.c_[1-z.sum(1),z];good=w.min(1)>=-1.e-8
        targets=i[good];a=self.e[j[good]]
        val=f[a]if f.ndim==2 else f[targets//initial[1],a.T].transpose(1,0,2)
        result[targets]=np.einsum('ij,ijk->ik',w[good],val)
        return result.reshape(initial)
def main():
    t=axes.loc['H']
    obs=read(O/'opt_points.csv')
    g=obs[(obs.orbit=='R096')&(obs.priority=='primary')&(obs['mode']=='nir')&(obs.method=='sinc')].copy()
    loc=g[['cx','cy']].to_numpy()
    meta=read(O/'mechanics.csv');rows=[];points=[]
    for cut in meta.cut.unique():
        q=dict(np.load(I/f'section{cut}.npz'))
        inter=Interpolate(q)
        data=np.load(O/f'field{cut}.npz')['du']
        u0=q['base']/365
        for start in range(0,len(data),5):
            sub=data[start:start+5]
            def traj(dt):
                z=np.tile(loc,(len(sub),1,1))
                for _ in range(round(10/dt)):
                    vel=sub+u0
                    h=inter.at(vel,z)
                    z=z+dt*inter.at(vel,z+h*.5*dt)
                return (z-loc)/10
            p=traj(.5);f=traj(.25)
            if start==0:base=p[0].copy()
            for j,item in enumerate(sub):
                idx=start+j;k=meta[(meta.cut==cut)&(meta.idx==idx)].iloc[0].to_dict()
                for how,value in [('instant',inter.at(item,loc)),('track',p[j]-base)]:
                    z=g[['ds','dn','cx','cy','ss','nn','valid']].copy()
                    z['du'],z['dv']=rotate(t,*value.T)
                    z['valid']&=np.isfinite(value).all(1)
                    if how=='track':points.append(z.assign(cut=cut,idx=idx))
                    for radius in (400,600):
                        result=metrics(z,radius)
                        rows.append(dict(**k,mode=how,dt_error=np.nanmax(np.linalg.norm((p[j]-f[j])*10,axis=1)),**result))
        print(cut,flush=True)
    save(rows,'projection');save(pd.concat(points,ignore_index=True),'model_points')
if __name__=='__main__':main()
