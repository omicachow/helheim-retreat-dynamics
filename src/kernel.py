"""P1 SSA, SI stress units, horizontal velocities in m per 365-day year.
No observation array is available to the solver beyond the exterior velocity trace.
"""
import csv, numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from pathlib import Path
R=Path(__file__).resolve().parents[1]
OUT=R/'results';OUT.mkdir(exist_ok=True)
sec=365*86400
def block(a,i,n):
    return coo_matrix((a.ravel(),(np.repeat(i,i.shape[1],axis=1).ravel(),np.tile(i,(1,i.shape[1])).ravel())),shape=(n,n)).tocsr()
def refine(q):
    n=len(q['X']);e=q['E'];ix=q['ix']
    edges=np.stack([np.sort(e[:,[i,(i+1)%3]],axis=1)for i in range(3)])
    ab,j,c=np.unique(edges.reshape(-1,2),axis=0,return_inverse=True,return_counts=True)
    a,b,d=e.T;u,v,w=n+j.reshape(3,-1)
    t={'E':np.vstack([np.c_[a,u,w],np.c_[u,b,v],np.c_[w,v,d],np.c_[u,v,w]]),
       'ix':np.r_[ix,n+np.flatnonzero(c==1)],'Z':q['Z'],'pts':np.pad(q['pts'],((0,0),(0,len(ab))))}
    for k,x in q.items():
        if k in t:continue
        if k.startswith('bc'):
            y=np.full((n,2),np.nan);y[ix]=x;t[k]=np.vstack([x,y[ab[c==1]].mean(1)])
        else:t[k]=np.concatenate([x,x[ab].mean(1)])
    return t
class SSA:
    def __init__(self,q):
        self.q=q; X,E,ix=[q[k] for k in ['X','E','ix']]
        self.n=n=len(X);self.ie=ie=(2*E[:,:,None]+[0,1]).reshape(len(E),6)
        self.free=np.flatnonzero(~np.isin(np.arange(n),ix))
        self.fi=(2*self.free[:,None]+[0,1]).ravel()
        d=X[E][:,1:]-X[E][:,:1]; inv=np.linalg.inv(d)
        self.grad=g=np.concatenate([-inv.sum(2,keepdims=True),inv],2)
        self.A=A=abs(np.linalg.det(d))/2;assert np.all(A>1.)
        G=np.zeros((len(E),3,6))
        G[:,0,::2]=g[:,0];G[:,1,1::2]=g[:,1];G[:,2,::2]=g[:,1];G[:,2,1::2]=g[:,0]
        self.K=G.transpose(0,2,1)@np.array([[1,.5,0],[.5,1,0],[0,0,.25]])@G
        for T in (np.array([[1.,2],[3,4]]),np.array([[0.,-2],[2,0]]),np.zeros((2,2))):
            strain=(G@(X@T.T+[15.,-5.]).ravel()[ie][:,:,None])[:,:,0]
            np.testing.assert_allclose(strain,np.tile([T[0,0],T[1,1],T[0,1]+T[1,0]],(len(E),1)),atol=1e-8)
        self.lap=block(A[:,None,None]*(g.transpose(0,2,1)@g),E,n)
    def harmonic(self,yr):
        ix=self.q['ix'];u=np.zeros((self.n,2));u[ix]=self.q['bc'+str(yr)]
        f=self.free;u[f]=spsolve(self.lap[f,:][:,f],-(self.lap@u)[f])
        assert np.isfinite(u).all()
        return u
    def parts(self,name):
        q=self.q;E=q['E'];A=self.A;K=self.K
        H=q['thickness'];S=q['surface']
        if name=='archive': H=q['H0'];S=q['S0']
        if name.startswith('dem'):
            S=q[name]
            if not np.isfinite(S).all():return None
            H=S-q['bed']
        if name in ('constH','membrane'):H=H*0+np.mean(H)
        if name in ('flat','membrane'):S=S*0
        if name=='axial':
            x=q['X']-q['Z'][0];s=x@(q['Z'][1]-q['Z'][0]);S=np.polyval(np.polyfit(s,S,1),s)
        assert np.min(H)>=10-1e-8
        L=(np.eye(3)*3+1)/6
        beta=((q['C'][E]@L.T)**2)*(q['N'][E]@L.T)/sec
        if name=='uniform':beta[:]=1.e5/(15*365)
        if name in ('nodrag','membrane'):beta[:]=0
        if name=='half':beta*=.5
        if name=='double':beta*=2
        b=A[:,None,None]/3*(L.T@(beta[:,:,None]*L))
        B=np.zeros_like(K);B[:,::2,::2]=b;B[:,1::2,1::2]=b
        h=H[E];slope=(self.grad@S[E][:,:,None])[:,:,0]
        F=-917*9.81*A[:,None,None]*(h+h.sum(axis=1,keepdims=True))[:,:,None]*slope[:,None,:]/12
        f=np.bincount(self.ie.ravel(),F.ravel(),2*self.n)
        k=2*A*h.mean(1)*q['rheo'][E].mean(1)/sec**(1/3)
        return f,k,B
    def solve(self,init,parts):
        f,k,B=parts;K=self.K;ie=self.ie;fi=self.fi;n=self.n
        def calc(u):
            x=u[ie];t=(K@x[:,:,None])[:,:,0];b=(B@x[:,:,None])[:,:,0]
            j=np.sum(x*t,axis=1)+1e-6;assert j.min()>0
            coeff=k*j**(-1/3)
            pot=np.sum(.75*coeff*j+.5*np.sum(x*b,axis=1))-u@f
            g=(np.bincount(ie.ravel(),(coeff[:,None]*t+b).ravel(),2*n)-f)[fi]
            return g,pot,coeff,t,j
        u=init.ravel().copy()
        for i in range(45):
            g,p,k1,t,j=calc(u)
            if not i:
                ref=max(1.,np.linalg.norm(f[fi]),np.linalg.norm(g))
                test=np.zeros_like(u);test[fi]=np.sin(fi/17)
                fd=(calc(u+.01*test)[1]-calc(u-.01*test)[1])/.02
                assert abs(fd-g@test[fi])<1e-5*ref*np.sqrt(len(fi))
            rel=np.linalg.norm(g)/ref
            if rel<1e-8:return u.reshape(-1,2),i,rel
            T=k1[:,None,None]*(K-(2./3)*t[:,:,None]*t[:,None,:]/j[:,None,None])+B
            M=block(T,ie,2*n)[fi,:][:,fi];step=spsolve(M,-g);dec=-g@step
            assert dec>0
            for l in range(28):
                new=u.copy();alpha=2.**(-l);new[fi]+=alpha*step
                if calc(new)[1]<=p-1.e-4*alpha*dec+1.e-13*abs(p):break
            else:raise RuntimeError('Armijo')
            u=new
        raise RuntimeError('Newton')
