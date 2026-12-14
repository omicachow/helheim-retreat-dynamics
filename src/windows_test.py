"""Timing stress tests. Nominal UTC dates, not a reconstruction of the radar mosaic."""
from base import *
from scipy.optimize import linprog
def main():
    rad=read(O/'radar_series.csv').query("mode=='nearest' and span==800").sort_values('layer')
    opt=read(O/'timing.csv').query("method in ['mid_f','mid_b']")
    epochs=load('epochs').set_index('layer').loc[rad.layer]
    dates0=pd.date_range('2026-06-16','2026-08-15')
    M=np.asarray([((dates0>=a)&(dates0<b)).astype(float)for a,b in zip(epochs.begin,epochs.end)])
    assert (M.sum(1)==24).all() and (rad.n==25).all()
    M/=24.
    B=np.repeat(np.eye(6),10,axis=0)
    D=np.r_[B,B[-1:]]
    F=np.diff(M,axis=0)
    assert np.allclose((F[1]@D)*24, [0,0,-5,-7,1,11])
    rows=[]
    for (orb,method),t in opt.groupby(['orbit','method']):
        t=t.sort_values('seg')
        assert (t.n==25).all() and (pd.to_datetime(t.start).values==dates0[:60:10].values).all()
        for v,sign in [('W',-1),('div',1)]:
            p=t[v].values*sign; y=rad[v].values*sign
            base=M@D@p
            # Free instrument offset cancels. Allow within-bin deviations, zero bin means.
            A=np.r_[np.c_[B.T,np.zeros(6)],F]
            b=np.r_[np.zeros(6),np.diff(y-base)]
            U=np.c_[np.r_[np.eye(61),-np.eye(61)],-np.ones(122)]
            fit=linprog(np.r_[np.zeros(61),1.],A_ub=U,b_ub=np.zeros(122),A_eq=np.c_[A,np.zeros(8)],b_eq=b,bounds=(None,None))
            assert fit.success and np.max(abs(A@fit.x[:-1]-b))<1e-8
            # Piecewise constant optical estimates, allow each radar composite arbitrary
            # nonnegative weights across overlapping bins, minimize max total variation.
            w=M@D
            mat=np.zeros((5,37))
            for i in range(3):
                mat[i,6*i:6*i+6]=1
                if i>0:
                    mat[i+2,6*i:6*i+6]=p
                    mat[i+2,0:6]=-p
            bounds=[(0,None) if k>0 else (0,0) for k in w.ravel()]+[(0,None)]*19
            ub=np.block([[np.eye(18),-np.eye(18),np.zeros((18,1))],[-np.eye(18),-np.eye(18),np.zeros((18,1))],[np.zeros((3,18)),np.repeat(np.eye(3),6,axis=1),-2*np.ones((3,1))]])
            lp=linprog(np.r_[np.zeros(36),1],A_ub=ub,b_ub=np.r_[w.ravel(),-w.ravel(),np.zeros(3)],A_eq=mat,b_eq=np.r_[np.ones(3),y[1:]-y[0]],bounds=bounds)
            assert lp.status in (0,2)
            if lp.success:
                q=lp.x[:18].reshape(3,6)
                assert np.ptp(q@p-y)<1e-7 and abs(lp.fun-abs(q-w).sum(1).max()*.5)<1e-7
            rows.append(dict(orbit=orb,method=method,metric='C' if v=='W' else v,
                         radar1=y[0],radar2=y[1],radar3=y[2],pred1=base[0],pred2=base[1],pred3=base[2],
                         last_radar=y[2]-y[1],last_pred=base[2]-base[1],
                         min_daily=fit.fun,analytic_bound=abs(b[-1])*24/10,weight_tv=lp.fun,weight_feasible=bool(lp.success)))
        pp=t[['W','div']].values*[-1,1]
        yy=rad[['W','div']].values*[-1,1]
        eq=np.zeros((7,37));eq[:3]=mat[:3]
        for i in (1,2):
            eq[1+i*2:3+i*2,6*i:6*i+6]=pp.T
            eq[1+i*2:3+i*2,:6]=-pp.T
        rhs=np.r_[np.ones(3),(yy[1:]-yy[0]).ravel()]
        cj=linprog(np.r_[np.zeros(36),1],A_ub=ub,b_ub=np.r_[w.ravel(),-w.ravel(),np.zeros(3)],A_eq=eq,b_eq=rhs,bounds=bounds)
        assert cj.status in (0,2)
        if cj.success:
            ww=cj.x[:18].reshape(3,6)
            assert np.ptp(ww@pp-yy,axis=0).max()<1e-7
        # Minimum worst coordinate residual, common weights, two unknown constant offsets.
        full=np.zeros((6,21))
        for i in range(3):
            full[2*i:2*i+2,6*i:6*i+6]=pp.T
            full[2*i:2*i+2,18:20]=np.eye(2)
        mat2=np.r_[full,-full];mat2[:,-1]=-1
        lp2=linprog(np.r_[np.zeros(20),1],A_ub=mat2,b_ub=np.r_[yy.ravel(),-yy.ravel()],A_eq=eq[:3,:21],b_eq=rhs[:3],bounds=bounds[:18]+[(None,None)]*2+[(0,None)])
        assert lp2.success and abs(abs(full@lp2.x-yy.ravel()).max()-lp2.fun)<1.e-7
        for row in rows[-2:]:row.update(joint_feasible=bool(cj.success),joint_tv=cj.fun,min_joint_residual=lp2.fun)
    pd.DataFrame(rows).to_csv(O/'window_test.csv',index=False,float_format='%.11g')
if __name__=='__main__':main()
