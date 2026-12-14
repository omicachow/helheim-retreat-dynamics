from measure import *
from fit import solve,Transformer
def optical():
    photos=load('photos')
    rows=read(I/'regions.csv').set_index('code')
    records=[]
    for code,g in photos.groupby('code'):
        u=rows.loc[code]
        assert g.pos.nunique()==4 and g.epsg.nunique()==1
        with np.load(I/'regional'/(code+'.npz'))as z:
            imgs=z['dn'].astype('f');c=int(z['c']);r=int(z['r'])
        x0=u.col*200-650000;y0=-650000-u.row*200
        ds,dn=np.mgrid[-400:401:200,-400:401:200].reshape(2,-1)
        x=x0+ds;y=y0+dn
        h=g.sort_values('pos').iloc[0]
        t=Transformer.from_crs(3413,int(h.epsg),always_xy=True)
        inv=Transformer.from_crs(int(h.epsg),3413,always_xy=True)
        xx,yy=t.transform(x,y);left=h.x0+c*10;top=h.y0-r*10
        loc=np.rint(np.c_[(xx-left)/10-.5,(top-yy)/10-.5]).astype(int)
        a=left+loc[:,0]*10+5;b=top-loc[:,1]*10-5
        cx,cy=inv.transform(a,b)
        v=pd.DataFrame(dict(code=code,ds=ds,dn=dn,cx=cx,cy=cy,ss=cx-x0,nn=cy-y0))
        for side in (0,1):
            i,j=g[g.side==side].sort_values('pos').itertuples()
            assert i.orbit==j.orbit
            dt=(j.time-i.time).total_seconds()/86400
            assert 4.9<dt<10.1
            field=solve(imgs[2*side],imgs[2*side+1],loc,10,dt)
            dx,dy=field['d'][:,2].T*10
            xx,yy=inv.transform(a+dx,b-dy)
            v['u'+str(side)]=(xx-cx)/dt;v['v'+str(side)]=(yy-cy)/dt
            v['ok'+str(side)]=field['ok']
            v['dt'+str(side)]=dt
            v['offset'+str(side)]=(i.time+(j.time-i.time)/2).tz_localize(None)
        records.append(v)
    save(pd.concat(records,ignore_index=True),'comparison_pixels')
def compare():
    z=np.load(I/'vector.npz');ids=z['code'].tolist()
    radar=z['v']/365.25
    pix=read(O/'comparison_pixels.csv');info=load('regions').set_index('code')
    epochs=load('epochs').set_index('layer')
    out=[]
    for code,g in pix.groupby('code'):
        r=info.loc[code];v=radar[ids.index(code)]
        assert len(g)==25
        assert np.allclose(g.ds,np.repeat(np.arange(-400,401,200),5))
        valid=(np.hypot(v[:,:,0],v[:,:,1])<20000/365.25)&(np.hypot(v[:,:,0],v[:,:,1])>0)
        ds=[(pd.Timestamp(g['offset'+str(j)].iloc[0])-epochs.loc[[r['first'],r['last']][j],'time']).total_seconds()/86400 for j in (0,1)]
        assert (epochs.loc[[r['first'],r['last']],'product']=='PROMICE').all()
        both=bool(min(g.dt0.iloc[0],g.dt1.iloc[0])>=9.9)
        match=g.ok0&g.ok1&valid.all(0)
        for kind in ('before','after','change'):
            h=g.copy()
            rr=h.assign(cx=h.ds,cy=h.dn,ss=h.ds,nn=h.dn)
            for k,c in enumerate(('u','v')):
                if kind=='change':
                    h['d'+c]=g[c+'1']-g[c+'0']
                    rr['d'+c]=v[1,:,k]-v[0,:,k]
                else:
                    side=int(kind=='after')
                    h['d'+c]=g[c+str(side)]
                    rr['d'+c]=v[side,:,k]
            h['valid']=rr['valid']=match
            a=metrics(h);b=metrics(rr)
            assert a['passed']==b['passed']
            row=dict(code=code,flow=r.flow,block=r.block,year=r.year,epoch=r.split,kind=kind,both=both,n=a['n'],passed=a['passed'],gap0=ds[0],gap1=ds[1])
            if a['passed']:
                for prefix,values in [('o',a),('p',b)]:
                    for k in ('u','v','W','S','dev','ex','ey','rms'):row[prefix+k]=values[k]
            out.append(row)
    save(out,'comparison')
if __name__=='__main__':
    import sys
    if 'measure' not in sys.argv:optical()
    if 'opt' not in sys.argv:compare()
