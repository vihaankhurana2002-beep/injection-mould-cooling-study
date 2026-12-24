"""Mould geometry, as measured from the STEP files (mm). Half model: x >= 0 is solved, x < 0 mirrors it.
Codes: 0 steel (cavity side), 1 steel (core side), 2 plastic, 3 water."""
import numpy as np
S,TAN=1.005,np.tan(np.radians(1.5))
def rrect(x,y,hx,hy,r):
    qx,qy=np.abs(x)-(hx-r),np.abs(y)-(hy-r)
    return np.hypot(np.maximum(qx,0),np.maximum(qy,0))+np.minimum(np.maximum(qx,qy),0)<=r
def shell(x,y,z,off,r):                       # tapered block with rounded edges, inset by off
    H=28*S-off; r=max(r,.05); t=np.clip(z-(H-r),0,r); d=r-np.sqrt(np.maximum(r*r-t*t,0))
    hx,hy=50*S-off-z*TAN-d,22.5*S-off-z*TAN-d
    return rrect(x,y,hx,hy,r)&(z>=0)&(z<=H)
BX,BY=42*S,14.5*S
def classify(x,y,z,core='A',wall=2.0,depth=44.0,loop_z=18.0,plugs=False,boss_od=5.0):
    w=wall*S; x=np.abs(x); m=np.where(z>=0,0,1).astype(np.int8)
    out=shell(x,y,z,0,2.5*S); inn=shell(x,y,z,w,2.5*S-w); roof=28*S-w
    m[out]=2; m[inn]=1
    rb=np.hypot(x-BX,np.abs(y)-BY); zz=(z>=0)&(z<=roof)
    m[zz&(rb<=boss_od/2*S)]=2; m[zz&(rb<=1.25*S)]=1
    m[(np.abs(y)>=9.9)&(np.hypot(np.abs(y)-14,z-48)<=4)]=3
    if core=='B':
        c=(np.hypot(y,z+15)<=3)
        for cx in (0,30): c|=(np.hypot(x-cx,y)<=5)&(z<=-30+depth)&(z>=(-20 if plugs else -31))
        m[c]=3
    if core=='C':
        def seg(a,b):
            a,b=np.array(a,float),np.array(b,float); u=b-a; L=np.linalg.norm(u); u/=L
            p=(x-a[0],y-a[1],z-a[2]); t=sum(pi*ui for pi,ui in zip(p,u))
            d2=sum((pi-t*ui)**2 for pi,ui in zip(p,u)); return (d2<=6.25)&(t>=-2.5)&(t<=L+2.5)
        Z=loop_z; c=seg((5,9,-34),(5,9,Z))|seg((5,9,Z),(33,9,Z))|seg((33,9,Z),(33,-9,Z))|seg((33,-9,Z),(0,-9,Z)); m[c&(z<=Z+2.5)]=3
    return m
