"""Build the scientific figures with local fonts and Poppler."""
from pathlib import Path
import subprocess,re
from reportlab.pdfgen import canvas
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfbase import pdfmetrics as fm
from reportlab.lib.colors import HexColor
from reportlab.lib.utils import ImageReader
from PIL import Image
import pandas as pd
import numpy as np
import math,json,os
R=Path(__file__).resolve().parents[1]
I=R/'input'; O=R/'results/validation'
fontdir=Path(os.environ.get('HELFONTS','C:/Windows/Fonts'))
for font,name in [('F','simsun.ttc'),('B','simhei.ttf'),('T','times.ttf'),('TB','timesbd.ttf')]:fm.registerFont(TTFont(font,str(fontdir/name)))
W,H=595,842
output=R/'figures'
output.mkdir(exist_ok=True)
def start(n,h):
    global c,H
    H=h
    c=canvas.Canvas(str(output/f'fig{n}.pdf'),pagesize=(518,h),invariant=1)
    c.translate(-39,0)
    c.setTitle('Helheim | Figure '+str(n))
    c.setAuthor('Helheim research')
def end(n):
    c.save()
    subprocess.run(['pdftoppm','-r','300','-singlefile','-png',str(output/f'fig{n}.pdf'),str(output/f'fig{n}')],check=True)

ink='#112D41'; grey='#455F70'; light='#E6EEF0';teal='#00796E';rust='#BB4C29'; blue='#225BA2';aqua='#E9F6F3'
def col(z):return HexColor(z)
def rect(x,y,w,h,f):
    c.setFillColor(col(f));c.rect(x,H-y-h,w,h,fill=1,stroke=0)
def ln(x,y,a,b,f=light,t=.7):
    c.setStrokeColor(col(f));c.setLineWidth(t);c.line(x,H-y,a,H-b)
def dot(x,y,r,f,stroke=None):
    c.setFillColor(col(f)); c.setLineWidth(.9);c.setStrokeColor(col(stroke or f));c.circle(x,H-y,r,stroke=int(bool(stroke)),fill=1)
def txt(x,y,s,z=10,f=ink,b=0,align='l',limit=0):
    font='B' if b else 'F';s=str(s)
    if s.isascii():font='TB' if b else 'T';z*=1.16
    width=fm.stringWidth(s,font,z)
    if limit and width>limit:raise ValueError((s,width,limit))
    c.setFillColor(col(f));c.setFont(font,z)
    {'l':c.drawString,'c':c.drawCentredString,'r':c.drawRightString}[align](x,H-y,s)
def read(name):return pd.read_csv(O/(name+'.csv'))

O=R/'results'
def curve(t,x,y,xf,yf,f,tick=1.55,dash=False):
    if dash:c.setDash([4,2])
    p=c.beginPath();prev=False
    for a,b in zip(t[x],t[y]):
        if not np.isfinite(b):prev=False;continue
        if prev:p.lineTo(xf(a),H-yf(b))
        else:p.moveTo(xf(a),H-yf(b))
        prev=True
    c.setStrokeColor(col(f));c.setLineWidth(tick);c.drawPath(p)
    c.setDash([])
def panel(x,y,w,h,xr,yr,xt,yt):
    X=lambda a:x+w*(a-xr[0])/(xr[1]-xr[0])
    Y=lambda b:y+h-h*(b-yr[0])/(yr[1]-yr[0])
    for a in xt:
        txt(X(a),y+h+13,'%g'%a,9,grey,0,'c')
        ln(X(a),y+h,X(a),y+h+3,grey)
    for b in yt:
        ln(x,Y(b),x+w,Y(b),grey if b==0 else light)
        txt(x-6,Y(b)+3.1,'%g'%b,9,grey,0,'r')
    return X,Y
def lab(x,y,s):txt(x,y,s,11.3,ink,1)
def key(x,y,f,t,dash=False):
    if dash:c.setDash([4,2])
    ln(x,y-3,x+23,y-3,f,1.9)
    c.setDash([])
    txt(x+29,y,t,10)


q=read('timing').query('method=="mid_f"').copy()
q['cw']=-q.W
def mark(x,y,f,solid):
    if solid:dot(x,y,3.3,f,'#ffffff')
    else:dot(x,y,3.5,'#ffffff',f)
start(1,206)
for a,(name,title,lo,hi,yt) in enumerate([('cw','Clockwise rotation rate',.34,.70,[.4,.5,.6,.7]),('div','Horizontal divergence',.13,.66,[.2,.3,.4,.5,.6])]):
    xl=73+255*a
    lab(xl-24,16,('A    'if a==0 else'B    ')+title)
    X,Y=panel(xl,36,201,121,(.8,6.2),(lo,hi),[],yt)
    for j in [2,4,6]:
        ln(X(j),Y(lo),X(j),Y(hi),light,.85)
    for o,f in [('R096',teal),('R139',rust)]:
        v=q[q.orbit==o];curve(v,'seg',name,X,Y,f,1.5,o=='R139')
        for i in v.itertuples():mark(X(i.seg),Y(getattr(i,name)),f,o=='R096')
    for j,l in enumerate(['Jun 21','Jul 1','Jul 11','Jul 21','Jul 31','Aug 10'],1):
        txt(X(j),173,l,8.5,grey,0,'c')
key(99,197,teal,'R096');key(201,197,rust,'R139',True);txt(345,197,'Ten-day midpoints, 2026',9,grey)
end(1)
def arrow(x,y,a,b,f):
    d=np.hypot(a,b)
    if d<.25:return
    ln(x,y,x+a,y+b,f,1.25)
    ex,ey=a/d,b/d
    h=min(d*.42,4.2)
    for side in [-1,1]:ln(x+a,y+b,x+a-h*ex+side*.57*h*ey,y+b-h*ey-side*.57*h*ex,f,1.15)
start(2,238)
g=read('paths').query("method=='mid_f' and orbit=='R096' and abs(ds)<=400 and abs(dn)<=400 and allpass==True")
for j,seg in enumerate([4,6]):
    xl=90+252*j
    lab(xl-37,16,['A    16-26 July','B    5-15 August'][j])
    f=[teal,blue][j]
    r=g[g.seg==seg].sort_values(['ds','dn']);v=g[g.seg==2].sort_values(['ds','dn'])
    vector=r[['du','dv']].values-v[['du','dv']].values; vector-=vector.mean(0)
    X,Y=panel(xl,32,165,165,(-560,560),(-560,560),[-400,0,400],[-400,0,400])
    for x in [-400,0,400]:ln(X(x),Y(-540),X(x),Y(540),light,1)
    for a,u in zip(r.itertuples(),vector):
        x=X(a.ds);y=Y(a.dn);dot(x,y,1.8,ink)
        arrow(x,y,u[0]*31,-u[1]*31,f)
    txt(xl+83,230,'Downstream offset (m)',9,grey,0,'c')
arrow(446,14,15.5,0,grey);txt(470,17,'0.5 m/day',8.7,grey)
end(2)
start(3,224)
lab(48,15,'A    Six successive windows')
lab(312,15,'B    Distance to collinearity')
X,Y=panel(80,40,189,134,(.36,.69),(.13,.66),[.4,.5,.6],[.2,.3,.4,.5,.6])
for o,f in [('R096',teal),('R139',rust)]:
    v=q[q.orbit==o];curve(v,'cw','div',X,Y,f,1.45,o=='R139')
    for r in v.itertuples():
        mark(X(r.cw),Y(r.div),f,o=='R096')
for r,(dx,dy) in zip(q[q.orbit=='R096'].itertuples(),[(-13,3),(2,15),(3,15),(10,2),(11,5),(-13,4)]):
    txt(X(r.cw)+dx,Y(r.div)+dy,r.seg,10,ink,1,'c')
txt(169,204,'Clockwise rate (per year)',9,grey,0,'c')
txt(80,31,'Divergence (per year)',9,grey)
T,J=panel(400,45,141,127,(-.002,.058),(-.25,4.25),[0,.02,.04],[])
z=read('triangles');v=read('null')
for j,(nm,p,f) in enumerate([('Near infrared',z[(z.source=='nir')&z.method.isin(['mid_f','mid_b'])&(z.dx==0)&(z.dy==0)&(z.order.astype(str)=='246')],teal),('Red',z[z.source=='red'],rust),('Affine input',v[v.method=='observed'],blue),('Linear null',v[v.method!='observed'],grey),('SSA tests',z[z.source=='model'],ink)]):
    y=J(4-j);txt(390,y+3,nm,9,ink,0,'r')
    a,b=p.epsilon.min(),p.epsilon.max()
    ln(T(a),y,T(b),y,f,2.5)
    for l in (a,b):ln(T(l),y-4,T(l),y+4,f,1.35)
txt(473,204,'Per year',9,grey,0,'c')
end(3)

start(4,209)
u=read('window_test').query("method=='mid_f'")
for j,(met,tit) in enumerate([('C','A    Clockwise rotation rate'),('div','B    Horizontal divergence')]):
    x=76+255*j;lab(x-28,15,tit)
    X,Y=panel(x,36,196,120,(.8,3.2),(.15,.65),[],[.2,.3,.4,.5,.6])
    for k,t in enumerate(['Jul 11','Jul 23','Aug 4'],1):
        txt(X(k),172,t,9,grey,0,'c')
    for i,(nm,f,orb) in enumerate([('pred',teal,'R096'),('pred',rust,'R139'),('radar',ink,'R096')]):
        a=u[(u.metric==met)&(u.orbit==orb)].iloc[0]
        arr=[a[nm+str(k)] for k in [1,2,3]]
        curve(pd.DataFrame(dict(t=[1,2,3],v=arr)),'t','v',X,Y,f,1.6,i==1)
        for k,r in enumerate(arr,1):mark(X(k),Y(r),f,i!=1)
key(76,198,ink,'PROMICE');key(210,198,teal,'R096, 24-day mean');key(388,198,rust,'R139, 24-day mean',True)
end(4)

start(5,207)
u=read('joint')
for j,(title,name,ref,sg) in enumerate([('A    Rotation per speed change','rW','modelMin',-1),('B    Expansion per speed change','rDiv','modelMax',1)]):
    x=75+255*j;lab(x-28,16,title)
    X,Y=panel(x,35,202,123,(.5,4.5),(0,.455),[],[0,.1,.2,.3,.4])
    for k,(m,r) in enumerate(u.groupby('cut'),1):
        a,b=sorted([sg*r[name].min(),sg*r[name].max()])
        x0=X(k);v=sg*r[ref].iloc[0]
        rect(x0-14,Y(v),12,Y(0)-Y(v),grey)
        ln(x0+7,Y(a),x0+7,Y(b),rust,2.5)
        for p in (a,b):ln(x0+2,Y(p),x0+12,Y(p),rust,1.8)
        txt(x0,173,'%g'%(m/1000),8.5,ink,0,'c')
rect(81,188,10,8,grey);txt(99,196,'SSA maximum',9);key(208,196,rust,'Optical range');txt(379,196,'Front cut, grid x (km)',9,grey)
end(5)
start(6,225)
u=read('comparison').query("epoch=='early' and passed")
for j,(title,kind,lo,hi,ticks) in enumerate([('A    First window','before',-.5,1.55,[-.5,0,.5,1,1.5]),('B    Change between windows','change',-.20,.20,[-.2,-.1,0,.1,.2])]):
    x=98+254*j;lab(x-49,16,title)
    txt(x,33,'Radar (per year)',9,grey)
    X,Y=panel(x,43,148,148,(lo,hi),(lo,hi),ticks,ticks)
    ln(X(0),Y(lo),X(0),Y(hi),grey)
    ln(X(lo),Y(lo),X(hi),Y(hi),'#9CB6C2',1.1)
    for r in u[u.kind==kind].itertuples():dot(X(r.oW),Y(r.pW),2.55,teal if not j else rust,'#FFFFFF')
    txt(x+74,221,'Optical (per year)',9,grey,0,'c')
end(6)
