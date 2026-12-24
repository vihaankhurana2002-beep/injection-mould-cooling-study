// Explicit 3D heat conduction on a non-uniform box grid. One call = n time steps.
#include <dispatch/dispatch.h>
#include <string.h>
void steps(float*T,float*W,const float*gx,const float*gy,const float*gz,const float*gb,const float*tb,const float*dc,long nx,long ny,long nz,long n){
  float*A=T,*B=W;
  for(long s=0;s<n;s++){
    const float*a=A; float*b=B;
    dispatch_apply(nx,dispatch_get_global_queue(QOS_CLASS_USER_INITIATED,0),^(size_t i){
      for(long j=0;j<ny;j++){
        long o=(i*ny+j)*nz;
        const float*t=a+o,*xm=i?t-ny*nz:t,*xp=i<nx-1?t+ny*nz:t,*ym=j?t-nz:t,*yp=j<ny-1?t+nz:t;
        const float*x1=gx+o,*x0=i?x1-ny*nz:x1,*y1=gy+o,*y0=j?y1-nz:y1,*z1=gz+o; const float*g=gb+o,*u=tb+o,*d=dc+o; float*r=b+o;
        #pragma clang loop vectorize(enable)
        for(long k=1;k<nz-1;k++)
          r[k]=t[k]+d[k]*(x1[k]*(xp[k]-t[k])+x0[k]*(xm[k]-t[k])+y1[k]*(yp[k]-t[k])+y0[k]*(ym[k]-t[k])+z1[k]*(t[k+1]-t[k])+z1[k-1]*(t[k-1]-t[k])+g[k]*(u[k]-t[k]));
        r[0]=t[0]+d[0]*(x1[0]*(xp[0]-t[0])+x0[0]*(xm[0]-t[0])+y1[0]*(yp[0]-t[0])+y0[0]*(ym[0]-t[0])+z1[0]*(t[1]-t[0])+g[0]*(u[0]-t[0]));
        long k=nz-1; r[k]=t[k]+d[k]*(x1[k]*(xp[k]-t[k])+x0[k]*(xm[k]-t[k])+y1[k]*(yp[k]-t[k])+y0[k]*(ym[k]-t[k])+z1[k-1]*(t[k-1]-t[k])+g[k]*(u[k]-t[k]));
      }});
    float*q=A;A=B;B=q;
  }
  if(A!=T) memcpy(T,A,sizeof(float)*nx*ny*nz);
}
