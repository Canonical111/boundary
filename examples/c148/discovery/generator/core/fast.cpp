// Double-precision chiral moments for search. Recheck with accurate.py.
// Coefficients and pole convention follow blocks.py. Arrays are C contiguous.
#include <cmath>
#include <vector>
#include <complex>
#include <algorithm>
using Z = std::complex<double>;
using std::vector;
extern "C" void moments(int L,int N,int nm,int nr,int n,int extn,double d,
    const Z *poles,const int *lev,const int *mirror,const Z *pref,const int *lens,
    const Z *factors,const Z *coupled,const Z *ctilde,
    const int *assign,const double *ext,const double *h,double *F,double *df) {
  vector<Z> work((N+1)*nm), r(nm), v(nm), dv(nm);
  vector<double> coef(N+1),dc(N+1),norm(L);
  const double twopi=6.283185307179586,lnq=-0.3690039313500128; // log(16) - pi
  for(int m=0;m<nr;m++){
    const int *ix=assign+4*m;
    double a=ext[ix[0]],b=ext[ix[1]],e=ext[ix[2]],f=ext[ix[3]];
    double A=2*(a+b+e+f)-6*d, Anorm=std::max(A,1.0);
    double x1=(a-b)*(a-b), y1=2*(a+b-2*d),x2=(e-f)*(e-f),y2=2*(e+f-2*d);
    bool even=a==b||e==f;
    norm[0]=1.;
    for(int k=1;k<L;k++)norm[k]=norm[k-1]*std::sqrt(k/(Anorm+k-1));
    std::fill(work.begin(),work.end(),Z(0.));
    for(int j=0;j<nm;j++){
        Z z=pref[j]; if(lev[j]%2)z*=(b-a)*(e-f);
        if(z!=Z(0.)){
            for(int i=lens[j];i<lens[j+1];i++){
                Z g=factors[i];
                z*=(x1+g*(g+y1))*(x2+g*(g+y2));
            }
        }
        r[j]=z; work[lev[j]*nm+j]=z;
    }
    for(int k=1+even;k<N;k+=1+even) {
        const Z *w=&work[k*nm];
        for(int j=0;j<nm && lev[j]+k<=N;j++){
            if(r[j]==Z(0.))continue;
            Z q=0.;
            const Z *c=coupled+nm*j,*t=ctilde+nm*j;
            for(int i=0;i<nm && lev[i]<=k;i++) q+=c[i]*w[i]+t[i]*std::conj(w[i]);
            work[(k+lev[j])*nm+j]=r[j]*q;
        }
    }
    for(int u=0;u<n;u++){
        double *p=F+(m*n+u)*L,*dp=df+(m*n+u)*L;
        std::fill(p,p+L,0.);std::fill(dp,dp+L,0.);
        for(int i=0;i<nm;i++){
            Z z=h[u]-poles[i];
            Z iv=z==Z(0.)?0.:1./z;
            v[i]=double(1+mirror[i])*iv;
            dv[i]=-v[i]*iv;
        }
        double base=std::exp(lnq*h[u]);
        for(int k=0;k<=N;k+=1+even){
            const Z *w=&work[k*nm];
            double t=k==0?1.:0.,dt=0.;
            for(int i=0;i<nm && lev[i]<=k;i++){
                t+=v[i].real()*w[i].real()-v[i].imag()*w[i].imag();
                dt+=dv[i].real()*w[i].real()-dv[i].imag()*w[i].imag();
            }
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
// Complex crossing residual with explicit real variables for C. Derivatives
// w.r.t. h include internal terms only. External motion is added in Python.
extern "C" void assemble(int L,int n,int nw,int nx,int p,
    const int *word,const int *fs,const int *ft, const int *ir,const int *ii,
    const int *sgn,const Z *U,const double *F,const double *dF,const double *scale,
    double *out,double *jac){
  for(int w=0;w<nw;w++){
    const int *a=word+4*w;
    int q[]={a[0]*p+a[1],a[2]*p+a[3],a[3]*p+a[0],a[1]*p+a[2]};
    for(int z=0;z<2;z++){
      int fid=z?ft[w]:fs[w];
      for(int m=0;m<n;m++){
        int id[]={q[2*z]*n+m,q[2*z+1]*n+m};
        Z fac=U[id[0]]*U[id[1]];
        const double *f=F+L*(fid*n+m),*df=dF+L*(fid*n+m);
        for(int k=0;k<L;k++){
          int row=2*(L*w+k);double *jr=jac+row*nx,*ji=jr+nx;
          double s=(z && !(k%2)?-1.:1.)/scale[w*L+k],t=f[k]*s;
          out[row]+=fac.real()*t;out[row+1]+=fac.imag()*t;
          if(m==0)continue;
          jr[m-1]+=df[k]*s*fac.real();ji[m-1]+=df[k]*s*fac.imag();
          for(int u=0;u<2;u++){
            int r=ir[id[u]],i=ii[id[u]];
            Z g=U[id[1-u]];
            if(r>=0){jr[r]+=t*g.real();ji[r]+=t*g.imag();}
            if(i>=0){double b=sgn[id[u]]*t;jr[i]-=b*g.imag();ji[i]+=b*g.real();}
          }
        }
      }
    }
  }
}
