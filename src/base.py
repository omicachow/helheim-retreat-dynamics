from pathlib import Path
import numpy as np,pandas as pd
import warnings
warnings.filterwarnings('ignore',message='All-NaN slice')
R=Path(__file__).resolve().parents[1];P=R.parent
I=R/'input';O=R/'results';W=R/'work'
for d in (I,O,W):d.mkdir(exist_ok=True,parents=True)
def read(p,**k):return pd.read_csv(p,dtype={'flow':str},**k)
def dates(q):
    for x in ('time','begin','end','date'):
        if x in q:q[x]=pd.to_datetime(q[x],format='mixed')
    return q
def load(k):return dates(read(I/(k+'.csv')))
def points(s,t,u):
    return s.x+s.tx*t-s.ty*u,s.y+s.ty*t+s.tx*u
