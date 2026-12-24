// Laguerre transform of arbitrary tables of descendant coefficients.
// Same stripped convention as higher.cpp. Counts and level are separate.
#include <cstddef>
#include <algorithm>
#include <cmath>
#include <vector>
extern "C" void transform_only(double c,int L,int N,int nr,int n, const int *assign,
        const double *ext,const double *h,const double *data,const double* ddata,double *F,double *df) {
  std::vector<double> norm(L);
  double d=(c-1)/24;
  const double twopi=6.283185307179586,lnq=-0.36900393135001197;
  for(int m=0;m<nr;m++){
    const int *ix=assign+4*m;
    double a[4]={ext[ix[0]],ext[ix[1]],ext[ix[2]],ext[ix[3]]};
    double A=2*(a[0]+a[1]+a[2]+a[3])-6*d, Anorm=std::max(A,1.0);
    norm[0]=1.;
    for(int k=1;k<L;k++)norm[k]=norm[k-1]*std::sqrt(k/(Anorm+k-1));
    for(int u=0;u<n;u++){
        double *p=F+(m*n+u)*L,*dp=df+(m*n+u)*L;
        const double *coef=data+(m*n+u)*(N+1), *dc=ddata+(m*n+u)*(N+1);
        std::fill(p,p+L,0.);std::fill(dp,dp+L,0.);
        double base=std::exp(lnq*h[u]);
        for(int k=0;k<=N;k++){
            double t=coef[k],dt=dc[k];
            if(t==0.&&dt==0.)continue;
            double x=twopi*(h[u]-d+k),q=t*base,dq=(dt+lnq*t)*base,old=0.,dold=0.;
            for(int j=0;j<L;j++){
                p[j]+=q*norm[j];dp[j]+=dq*norm[j];
                double b1=A+2*j-x,b2=A+j-1;
                double next=(b1*q-b2*old)/(j+1),dnext=(b1*dq-b2*dold-twopi*q)/(j+1);
                old=q;q=next;dold=dq;dq=dnext;
            }
        }
    }
  }
}
