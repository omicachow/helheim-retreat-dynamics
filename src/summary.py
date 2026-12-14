from measure import *
from scipy.stats import rankdata
def bootstrap():
    t=read(O/'comparison.csv');q=t[t.passed].copy();rows=[];rng=np.random.default_rng(76131)
    for (period,k),data in q.groupby(['epoch','kind']):
        for key,d in [('pooled',data),('pair10',data[data.both]),('line',data.groupby(['block','flow'],as_index=False)[['oW','pW','odev','pdev']].mean())]:
            if not len(d):continue
            a,b=d.oW.values,d.pW.values
            def rho(i):
                # tie ranks matter when blocks repeat
                x=rankdata(a[i],axis=1);y=rankdata(b[i],axis=1)
                x-=x.mean(axis=1,keepdims=True);y-=y.mean(axis=1,keepdims=True)
                with np.errstate(invalid='ignore'):
                    return (x*y).sum(1)/np.sqrt((x*x).sum(1)*(y*y).sum(1))
            def stats(i):
                return np.array([rho(i),np.mean(a[i]*b[i]>0,axis=1),np.median(abs(a[i]-b[i]),axis=1)]).T
            g=[np.flatnonzero(d.block.values==s)for s in sorted(set(d.block))]
            rec=dict(epoch=period,kind=k,group=key,n=len(d),nf=d.flow.nunique(),nb=len(g),equal=int((a*b>0).sum()),o_sup=sum(abs(a)>d.odev),p_sup=sum(abs(b)>d.pdev),two=sum((abs(a)>d.odev)&(abs(b)>d.pdev)),maxo=max(abs(a)))
            fields=['rho','fraction','difference']
            rec.update(zip(fields,stats(np.arange(len(a))[None,:])[0]))
            if len(g)>=6:
                pools={}
                for draw in rng.integers(len(g),size=(5000,len(g))):
                    i=np.concatenate([g[j]for j in draw]);pools.setdefault(len(i),[]).append(i)
                reps=np.vstack([stats(np.stack(batch))for batch in pools.values()])
                lo,hi=np.nanquantile(reps,[.025,.975],axis=0)
                rec.update(zip([f+'Lo'for f in fields],lo));rec.update(zip([f+'Hi'for f in fields],hi))
            rows.append(rec)
    save(rows,'estimates')
def envelopes():
    m=read(O/'model_points.csv')
    obs=read(O/'opt_points.csv')
    obs=obs[(obs.priority=='primary')&(obs['mode']=='nir')&(obs.method=='sinc')]
    meta=read(O/'mechanics.csv')
    rows=[];scores=[]
    for cut,q in m.groupby('cut'):
        base=q[q.idx==0].set_index(['ds','dn'])
        nom=q.groupby(['ds','dn']).valid.all()&obs.groupby(['ds','dn']).valid.all()
        for idx,v in q.groupby('idx'):
            k=meta[(meta.cut==cut)&(meta.idx==idx)].iloc[0]
            z=v.set_index(['ds','dn']);z['valid']=nom
            assert np.allclose(z.cx,base.cx)
            rows.append(dict(cut=cut,case=str(idx),type=k['type'],amp=k.amplitude,off=k.offset,**metrics(z.reset_index())))
        for orbit,t in obs.groupby('orbit'):
            z=t.set_index(['ds','dn']);z['valid']=nom
            assert np.allclose(z.cx,base.cx)
            rows.append(dict(cut=cut,case=orbit,type='image',amp=np.nan,off=np.nan,**metrics(z.reset_index())))
    d=pd.DataFrame(rows)
    d['rW']=d.W/d.u;d['rDiv']=d['div']/d.u
    for cut,h in d.groupby('cut'):
        v=h[h.type.isin(['front','bed'])];b=h[h.type=='image']
        assert min(v.u)>0 and v.passed.all() and b.passed.all()
        for row in b.itertuples():
            scores.append(dict(cut=cut,n=row.n,orbit=row.case,wmin=v.rW.min(),wmax=v.rW.max(),W=row.W,rW=row.rW,divmax=v.rDiv.max(),div=row.div,rDiv=row.rDiv,
                u=row.u,min_u_spin=row.W/v.rW.min(),min_u_div=row.div/v.rDiv.max()))
    save(d,'common');save(scores,'bounds')
if __name__=='__main__':bootstrap();envelopes()
