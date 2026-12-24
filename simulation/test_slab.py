"""Known-answer test: a 2 mm hot plastic sheet with both faces held at 50 C (exact series solution)."""
import numpy as np,sim,math
for n in (8,16):
    dx=2e-3/n; k,rc=.18,1050*1900.; sh=(3,3,n); A=1e-6; one=np.ones(sh,np.float32); G0=np.zeros(sh,np.float32)
    gz=np.zeros(sh,np.float32); gz[:,:,:-1]=k*A/dx; gb=np.zeros(sh,np.float32); gb[:,:,0]=gb[:,:,-1]=k*A/(dx/2)
    cv=rc*A*dx; dt=.2*rc*dx*dx/k; T=np.full(sh,230.,np.float32); W=T.copy(); t=0; pr=None
    while T.max()>90: pr=T.max(); sim.L.steps(T,W,G0.copy(),G0.copy(),gz,gb,one*50,one*np.float32(dt/cv),*sh,1); t+=dt
    a=k/rc; f=lambda t:50+180*sum(4/math.pi/(2*i+1)*(-1)**i*math.exp(-(2*i+1)**2*math.pi**2*a*t/4e-6) for i in range(20))
    lo,hi=.1,60
    for _ in range(60): m=(lo+hi)/2; lo,hi=(m,hi) if f(m)>90 else (lo,m)
    print(n,'cells: solver %.3f s, exact %.3f s, error %.1f%%'%(t,lo,100*(t/lo-1)))
