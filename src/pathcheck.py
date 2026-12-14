from timing import *
from radar import segment
from itertools import combinations
@lru_cache(18)
def red(i):
    r=h.loc[i]
    with np.load(I/'red'/f'{i}.npz') as z:
        a=r.col-int(z['c0']);b=r.row-int(z['r0']);im=z['dn'];height,width=im.shape
        raw=np.zeros((420,420),'f')
        xl=max(0,a-210);yl=max(0,b-210);xh=min(a+210,width);yh=min(b+210,height)
        raw[yl-b+210:yh-b+210,xl-a+210:xh-a+210]=im[yl:yh,xl:xh]
    return raw,r.x0+(r.col-210)*10,r.y0-(r.row-210)*10
def geom(x,y):
    x=np.asarray(x);y=np.asarray(y)
    c=(x[1]-x[0])*(y[2]-y[0])-(x[2]-x[0])*(y[1]-y[0])
    span=np.hypot(x-np.roll(x,1),y-np.roll(y,1)).max()
    return dict(area2=c,epsilon=abs(c)/(2*span)if span>0 else 0.,extent=span)
def trip(source,group,method,g,key='246',dx=0,dy=0):
    d=dict(source=source,group=group,method=method,order=key,dx=dx,dy=dy,n=g.n.min(),passed=bool(g.passed.all()))
    if d['passed']:
        d.update(geom(-g.W,g['div']))
        for j,w in enumerate(g.itertuples(),1):d.update({f'W{j}':w.W,f'div{j}':w.div})
    return d
def main():
    data=[];scores=[];sequence=[];ex=[]
    obs=read(O/'neighbour.csv')
    for (orb,method,dx,dy),g in obs.groupby(['orbit','method','dx','dy']):
        for trio in combinations(range(1,7),3):
            scores.append(trip('nir',orb,method,g[g.seg.isin(trio)].sort_values('seg'),''.join(map(str,trio)),dx,dy))
    for orb,d in [('R096',0),('R139',1)]:
        for method in ['mid_f','mid_b']:
            ss=[]
            for i,j in [(382,391),(400,409),(418,427)]:
                if method=='mid_b':i,j=j,i
                ss.append(observe(i+d,j+d,method,red)[1])
            ok=np.logical_and.reduce([z.valid.values for z in ss])
            m=pd.DataFrame([metrics(z.assign(valid=ok))for z in ss])
            scores.append(trip('red',orb,method,m))
    epochs=load('epochs').query('product=="PROMICE"').set_index('layer')
    nearest=[(epochs.time-pd.Timestamp('2026-07-01')-pd.Timedelta(days=20*i)).abs().idxmin()for i in range(3)]
    for mode,ids in [('outside',[5310,5311,5314]),('edge',[5310,5311,5313]),('nearest',nearest)]:
        ss=[]
        for i in ids:
            y=segment('H',1600,i,i)
            ss.append(y.assign(du=y.u0,dv=y.v0))
        ok=np.logical_and.reduce([z.valid.values for z in ss])
        for h0 in [400,600]:
            m=pd.DataFrame([metrics(z.assign(valid=ok),h0)for z in ss])
            k=trip('radar','/'.join(map(str,ids)),mode+str(2*h0),m)
            scores.append(k)
            for seg,(i,row) in enumerate(zip(ids,m.to_dict('records'))):
                sequence.append(dict(layer=i,mode=mode,seg=seg+1,**row))
    c=read(O/'centered.csv')
    raw=read(O/'paths.csv')
    pt=read(O/'centered_points.csv')
    for cut,v in c.groupby('cut'):
        zero=v[v.type=='base']
        for (kind,y),z in v[v.type!='base'].groupby(['type','offset']):
            a=pd.concat([zero,z.sort_values('amplitude')],ignore_index=True)
            assert len(a)==3
            scores.append(trip('model',str(cut),kind+str(y),a,'0/10/40'))
        if not v.passed.all():continue
        b=v[v.type!='base'];assert (b.u>0).all()
        x=pt[(pt.cut==cut)&(pt.idx==0)].set_index(['ds','dn'])
        for (orb,method),z in raw[raw.method.isin(['mid_f','mid_b'])].groupby(['orbit','method']):
            m=[]
            for j in [2,4,5,6]:
                q=z[z.seg==j].set_index(['ds','dn']);q['valid']=q.allpass&x.valid
                m.append(metrics(q.reset_index()))
            if not all(q['passed']for q in m):continue
            r,s,t2,z2=m
            q=np.array([t2[name]-r[name]for name in ['u','W','div']])
            a=geom([-j['W']for j in [r,s,z2]],[j['div']for j in [r,s,z2]])
            mr=(b.W/b.u).min();mx=(b['div']/b.u).max()
            ex.append(dict(cut=cut,n=r['n'],orbit=orb,method=method,deltaU=q[0],W=q[1],div=q[2],modelMin=mr,modelMax=mx,rW=q[1]/q[0],rDiv=q[2]/q[0],minU1=q[1]/mr,minU2=q[2]/mx,**a))
    save(scores,'triangles');save(sequence,'radar_series');save(ex,'joint')
if __name__=='__main__':main()
