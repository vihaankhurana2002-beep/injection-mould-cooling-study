"""3D heat simulation of the mould. usage: python3 sim.py '{"name":"B2","core":"B","wall":2.0}'"""
import numpy as np,ctypes,json,sys,time,os
import geom
here=os.path.dirname(os.path.abspath(__file__)); L=ctypes.CDLL(os.path.join(here,'heat.dylib'))
fp=np.ctypeslib.ndpointer(np.float32,flags='C'); L.steps.argtypes=[fp]*8+[ctypes.c_long]*4
DEF=dict(core='A',wall=2.0,depth=44.0,loop_z=18.0,k_steel=30.,k_core=None,flow=4.0,Tm=230.,Te=90.,Tw=50.,Tair=30.,h_air=10.,h_c=2500.,h_land=10000.,
         kp=.18,rcp=1050*1900.,rcs=7800*460.,open=6.,f=1.0,tol=.05,maxc=40,crit='all',boss_od=5.0,k_pin=None)
def axis(segs,f):
    e=[segs[0][0]]
    for a,b,d in segs: n=max(1,int(np.ceil((b-a)/d*f-1e-9))); e+=list(np.linspace(a,b,n+1)[1:])
    return np.array(e)
def h_water(Q,d_h,area):
    v=Q/6e4/(area*1e-6); Re=v*d_h*1e-3/5.5e-7; return .023*Re**.8*3.55**.4*.64/(d_h*1e-3)
class Model:
    def __init__(s,**k):
        p=s.p={**DEF,**k}; f=p['f']
        d=2*geom.S/8                                     # wall cells: exactly 6, 8 or 12 across a 1.5, 2 or 3 mm wall
        ex=axis([(0,39.6,1),(39.6,44.85,d),(44.85,46.05,.5),(46.05,46.05+18*d,d),(46.05+18*d,54,.6),(54,75,1.5)],f)
        yp=[(0,6,.75),(6,11.9,.5),(11.9,17.25,d),(17.25,18.7,.5),(18.7,18.7+16*d,d),(18.7+16*d,26,.6),(26,47.5,1.5)]; e=axis(yp,f); ey=np.r_[-e[:0:-1],e]
        H=28*geom.S; ez=axis([(-30,-1,1),(-1,0,.5),(0,13,.75),(13,H-12*d,.5),(H-12*d,H,d),(H,31,.5),(31,43,1.5),(43,53,1),(53,60,1.75)],f)
        s.c=[(q[1:]+q[:-1])/2 for q in (ex,ey,ez)]; s.d=[np.diff(q) for q in (ex,ey,ez)]; s.e=(ex,ey,ez)
        X,Y,Z=np.meshgrid(*s.c,indexing='ij')
        m=s.m=geom.classify(X.ravel(),Y.ravel(),Z.ravel(),p['core'],p['wall'],p['depth'],p['loop_z'],plugs=True,boss_od=p['boss_od']).reshape(X.shape); s.shape=m.shape
        s.pl=m==2; s.wat=m==3
        s.boss=s.pl&(np.hypot(X-geom.BX,np.abs(Y)-geom.BY)<=3.6)&(Z<=28*geom.S); s.shellm=s.pl&~s.boss
        kc=p['k_core'] or p['k_steel']; K=np.choose(m,[p['k_steel'],kc,p['kp'],1.]); C=np.where(s.pl,p['rcp'],p['rcs'])
        if p['k_pin']: K[(np.hypot(X-geom.BX,np.abs(Y)-geom.BY)<=1.25*geom.S)&(m==1)]=p['k_pin']
        Q=p['flow']; h=np.zeros(m.shape)
        h[s.wat&(Z>28)]=h_water(Q,8,np.pi*16)
        if p['core']=='B': h[s.wat&(Z<28)]=h_water(Q,6,np.pi*9); h[s.wat&(Z<28)&(np.minimum(np.hypot(X,Y),np.hypot(X-30,Y))<=5)]=h_water(Q,4*31.8/24.5,31.8)
        if p['core']=='C': h[s.wat&(Z<28)]=h_water(Q,5,np.pi*6.25)
        s.h=sorted(set(np.round(h[h>0]))); h*=np.pi/4        # stair-stepped round holes have 4/pi too much wall area
        D=np.meshgrid(*s.d,indexing='ij'); V=D[0]*D[1]*D[2]*1e-9
        gb=np.zeros(m.shape); gt=np.zeros(m.shape); s.G={}
        def pair(ax,closed):
            a=[slice(None)]*3; b=[slice(None)]*3; a[ax]=slice(None,-1); b[ax]=slice(1,None); a,b=tuple(a),tuple(b)
            A=(V[a]/D[ax][a])*1e3; ma,mb=m[a],m[b]; ra,rb=D[ax][a]*5e-4/K[a],D[ax][b]*5e-4/K[b]
            R=ra+rb; pp=(ma==2)^(mb==2); R=R+pp/p['h_c']; land=((ma==0)&(mb==1))|((ma==1)&(mb==0)); R=R+land/p['h_land']
            g=A/R; wa,wb=ma==3,mb==3; g[wa|wb]=0
            if closed:                                   # water faces are the same open or closed
                q=np.where(wa&~wb,A/(rb+1/np.maximum(h[a],1)),0); gb[b]+=q; gt[b]+=q*p['Tw']
                q=np.where(wb&~wa,A/(ra+1/np.maximum(h[b],1)),0); gb[a]+=q; gt[a]+=q*p['Tw']
            else: g[land|(ma==2)|(mb==2)]=0
            G=np.zeros(m.shape,np.float32); G[a]=g; return G
        s.G[1]=[pair(i,1) for i in range(3)]; s.G[0]=[pair(i,0) for i in range(3)]
        s.gw=gb.copy()
        for ax,side in ((0,-1),(1,0),(1,-1),(2,0),(2,-1)):
            i=[slice(None)]*3; i[ax]=side; i=tuple(i); q=np.where(m[i]!=3,p['h_air']*V[i]/D[ax][i]*1e3,0); gb[i]+=q; gt[i]+=q*p['Tair']
        s.gb=gb.astype(np.float32); s.tb=np.where(gb>0,gt/np.maximum(gb,1e-30),0).astype(np.float32)
        cv=C*V; s.cv=cv; s.p_v=V.ravel(); tot=gb.copy()
        for ax,G in enumerate(s.G[1]):
            tot+=G; b=[slice(None)]*3; a=[slice(None)]*3; b[ax]=slice(1,None); a[ax]=slice(None,-1); tot[tuple(b)]+=G[tuple(a)]
        s.dt=.9*float((cv/np.maximum(tot,1e-30))[~s.wat].min()); s.dc=np.where(s.wat,0,s.dt/cv).astype(np.float32)
        s.W=np.zeros(m.shape,np.float32); s.ishell=np.flatnonzero(s.shellm); s.iboss=np.flatnonzero(s.boss)
    def run(s,T,n,closed): L.steps(T,s.W,*s.G[closed],s.gb,s.tb,s.dc,*s.shape,n)
    def hot(s,T,idx,q=.99):                               # temperature that 99% of the volume is below
        v=T.ravel()[idx]; k=np.argpartition(v,int(.95*len(v))); hi=k[int(.95*len(v)):]; o=hi[np.argsort(-v[hi])]; w=s.p_v[idx]
        return float(v[o][np.searchsorted(np.cumsum(w[o]),(1-q)*w.sum())])
    def cycle(s,T,keep=False,frames=None):
        p=s.p; T=T.copy(); T[s.pl]=p['Tm']; big=max(1,round(.1/s.dt)); n=0; ts=tb=None; qa=0; fr=[]; nx=0; t=0; pt=0
        while t<120:
            if frames and t>=nx-1e-6: fr.append(frames(T)); nx+=1
            a=s.hot(T,s.ishell); b=s.hot(T,s.iboss)
            if ts is None and a<p['Te']: ts=t-(t-pt)*(p['Te']-a)/(la-a)
            if tb is None and b<p['Te']: tb=t-(t-pt)*(p['Te']-b)/(lb-b)
            la,lb,pt=a,b,t
            if (ts is not None or p['crit']=='boss') and (tb is not None or p['crit']=='shell'): break
            g=min([v for v,q in ((a,ts),(b,tb)) if q is None])-p['Te']; n=max(4,min(big,int(big*g/3)))
            if keep: qa+=float((s.gb*(T-s.tb)).sum(dtype=float))*n*s.dt
            s.run(T,n,1); t+=n*s.dt
        end=T.copy(); no=round(p['open']/s.dt)
        if keep:
            for _ in range(20): qa+=float((s.gb*(T-s.tb)).sum(dtype=float))*no/20*s.dt; s.run(T,max(1,no//20),0)
        else: s.run(T,no,0)
        T[s.pl]=0
        return T,end,dict(t_shell=ts,t_boss=tb,cool=t,qw=qa),fr
    def solve(s,T0=None,log=False):
        t0=time.time(); st=~s.pl&~s.wat; x=np.full(s.shape,60.,np.float32) if T0 is None else T0; x[s.pl]=0; Xs,Fs=[],[]
        for c in range(s.p['maxc']):
            F,end,r,_=s.cycle(x); d=(F-x)[st]; err=float(np.abs(d).max())
            if log: print('  cycle',c,'change %.2f C'%err,{k:v and round(v,2) for k,v in r.items()},'%.0fs'%(time.time()-t0),flush=True)
            if err<s.p['tol'] and c>1: break
            Xs.append(x[st].astype(float)); Fs.append(F[st].astype(float)); Xs,Fs=Xs[-5:],Fs[-5:]; new=Fs[-1]
            if len(Xs)>1:                                    # Anderson acceleration: jumps to the settled state faster
                R=[f-a for f,a in zip(Fs,Xs)]; dR=[R[-1]-q for q in R[:-1]]; N=np.array([[np.dot(a,b) for b in dR] for a in dR]); g=np.linalg.solve(N+1e-8*np.trace(N)*np.eye(len(dR)),np.array([np.dot(a,R[-1]) for a in dR])); assert np.isfinite(g).all()
                new=Fs[-1]-sum(gi*(Fs[-1]-fi) for gi,fi in zip(g,Fs[:-1]))
            x=np.zeros(s.shape,np.float32); x[st]=np.clip(new,20,200)
        s.cyc=c+1; s.err=err; return x
def warm(**k):                                            # settle a coarse copy first, then map it to the fine grid
    fine=Model(**k); c=Model(**{**k,'f':.5*fine.p['f'],'tol':.02,'maxc':60}); x=c.solve(); near=[np.clip(np.searchsorted(c.e[i],fine.c[i])-1,0,c.shape[i]-1) for i in range(3)]
    st=~c.pl&~c.wat; m=float(x[st].mean()); x=np.where(st,x,m); print('  coarse: %d cycles, drift %.3f, t=%.2f'%(c.cyc,c.err,c.cycle(np.where(st,x,0).astype(np.float32))[2]['cool']),flush=True)
    y=x[np.ix_(*near)].astype(np.float32); y[fine.wat]=fine.p['Tw']; return fine,fine.solve(y,log=True)
def surf(M,T):                                              # moulding-surface temperatures, area weighted
    o={}; m=M.m; D=M.d
    for code,nm in ((1,'core'),(0,'cavity')):
        v=[];w=[]
        for ax in range(3):
            for a,b in ((slice(None,-1),slice(1,None)),(slice(1,None),slice(None,-1))):
                i=[slice(None)]*3;j=[slice(None)]*3;i[ax]=a;j[ax]=b;i,j=tuple(i),tuple(j); q=(m[i]==code)&(M.shellm[j]); ix=np.nonzero(q); full=[ix[n]+((a.start or 0) if n==ax else 0) for n in range(3)]
                ar=np.prod([D[n][full[n]] for n in range(3) if n!=ax],axis=0); v.append(T[i][q]); w.append(ar)
        v=np.concatenate(v);w=np.concatenate(w); k=np.argsort(v); cw=np.cumsum(w[k])/w.sum(); q=lambda f:float(v[k][np.searchsorted(cw,f)])
        o[nm]=dict(mean=float((v*w).sum()/w.sum()),p1=q(.01),p99=q(.99),max=float(v.max()),min=float(v.min()))
    return o
if __name__=='__main__':
    k=json.loads(sys.argv[1]); name=k.pop('name'); t0=time.time(); M,x=warm(**k); F,end,r,_=M.cycle(x,keep=True)
    q=float(M.cv[M.pl].sum())*1; Tp=end[M.pl]; w=M.cv[M.pl]; r['q_plastic']=float((w*(M.p['Tm']-Tp)).sum()); o=surf(M,end); g=end[M.shellm]; gw=M.cv[M.shellm]
    r.update({**M.p,**k}); r['wall_mean']=float((g*gw).sum()/gw.sum()); r['wall_p99']=M.hot(end,M.ishell); r['boss_p99']=M.hot(end,M.iboss); r.update(name=name,cells=int(np.prod(M.shape)),dt=M.dt,cycles=M.cyc,err=M.err,h=[float(v) for v in M.h],surf=o,part_mean=float((g*gw).sum()/gw.sum()),part_std=float(np.sqrt(np.cov(g,aweights=gw))),boss_max=float(end[M.boss].max()),sec=round(time.time()-t0))
    os.makedirs(here+'/out',exist_ok=True); r={a:(float(b) if isinstance(b,np.floating) else b) for a,b in r.items()}; json.dump(r,open(f'{here}/out/{name}.json','w'),indent=1); np.savez_compressed(f'{here}/out/{name}.npz',T=end.astype(np.float32),m=M.m,x=M.e[0],y=M.e[1],z=M.e[2],start=x); print(json.dumps(r))
