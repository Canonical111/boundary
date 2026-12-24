// Fast discrete boundary four-point fits using the same real rational
// interpolation tables, unrestricted Hermitian tensor and row norm as
// sub87/discrete.py. Use separate MPFR evaluation to audit the output.
#ifdef __APPLE__
#include <Accelerate/Accelerate.h>
#else
#include <cblas.h>
extern "C" void dpotrf_(char*,int*,double*,int*,int*);
extern "C" void dpotrs_(char*,int*,int*,double*,int*,double*,int*,int*);
#endif
#include <vector>
#include <cmath>
#include <algorithm>
#include <complex>
#include <limits>
#include <numeric>
using namespace std;
namespace finite87 {
using VI=vector<int>;
using V=vector<double>;
using Z=complex<double>;
const double inf=numeric_limits<double>::infinity();
double normsq(const V& x){return cblas_ddot((int)x.size(),x.data(),1,x.data(),1);}
void mult(int r,int c,int k,const double* A,const double* B,double* C,int lda=0,int ldb=0,int ldc=0){
    cblas_dgemm(CblasRowMajor,CblasNoTrans,CblasNoTrans,r,c,k,1.,A,lda?lda:k,B,ldb?ldb:c,0.,C,ldc?ldc:c);
}
struct Problem{
    int e,n,nx,nw,M,L,nd,T,ns,N,R,pno,stride;
    const int *po,*sp,*rows,*indices,*pattern,*active;
    const double *cen,*width,*D,*nodes,*bw,*base,*zz,*lines,*wt,*lo,*hi,*scale,*pole;
    V B,DB,F,DF,Q,Y,diag,mix,logw,dlogw,den,dg,dch;
    VI seg,occupied;
    int evaluations=0;
    Problem(const int* shape,const int** j,const double** a):
        e(shape[0]),n(shape[1]),nx(shape[2]),nw(shape[3]),M(shape[4]),L(shape[5]),
        nd(shape[6]),T(shape[7]),ns(shape[8]),N(shape[9]),R(shape[10]),pno(shape[11]),stride(M*L),
        po(j[0]),sp(j[1]),rows(j[2]),indices(j[3]),pattern(j[4]),active(j[5]),
        cen(a[0]),width(a[1]),D(a[2]),nodes(a[3]),bw(a[4]),base(a[5]),zz(a[6]),lines(a[7]),wt(a[8]),
        lo(a[9]),hi(a[10]),scale(a[11]),pole(a[12]),B(n*N),DB(n*N),F((n+1)*stride*(1+nd)),DF(n*stride),
        Q((N+1)*stride*(1+nd)),Y((n+1)*stride),diag(n*12),mix(T*(1+nd)),
        logw(n*M),dlogw(n*M),den(n*2),dg(n*2),dch(n*2),seg(n),occupied(ns+1){}
    void bary(const double *x,bool grad){
        fill(occupied.begin(),occupied.end(),0);
        for(int i=0;i<n;i++){
            int t=int(lower_bound(lines,lines+ns-1,x[i])-lines);
            seg[i]=t;occupied[t]++;
            double *s=B.data()+i*N,*ds=DB.data()+i*N;
            int k=sp[t],l=sp[t+1];
            auto z=lower_bound(nodes+k,nodes+l,x[i]);
            int j=int(z-nodes);
            if(j==l||(j>k&&abs(nodes[j-1]-x[i])<abs(nodes[j]-x[i])))--j;
            // The nearest pole in the barycentric formula cancels
            // analytically even when x[i] is a node.
            double u=x[i]-nodes[j],sum=0.,der=0.;
            for(int v=k;v<l;v++){
                double dx=x[i]-nodes[v],r=1./(v==j?1.:dx);
                double f=v==j?1.:r*u;
                s[v]=bw[v]*f;sum+=s[v];
                if(grad){ds[v]=bw[v]*r*(1.-f);der+=ds[v];}
            }
            double d=1./sum;
            for(int v=k;v<l;v++){
                s[v]*=d;
                if(grad)ds[v]=(ds[v]-s[v]*der)*d;
            }
        }
    }
    void interpolate(const double *x,bool grad){
        int p=grad?nd+1:1;
        double a[12][9];
        for(int i=0;i<nd;i++){
            double t=(x[i<e?i:nx-1]-cen[i])/width[i];a[i][0]=1.;
            for(int j=1;j<9;j++)a[i][j]=a[i][j-1]*t;
        }
        for(int t=0;t<T;t++){
            for(int j=0;j<p;j++){
                double y=1.;
                for(int i=0;i<nd;i++){
                    int k=po[t*nd+i];
                    y*=i==j-1?(k?k*a[i][k-1]/width[i]:0.):a[i][k];
                }
                mix[j*T+t]=y;
            }
        }
        bary(x,grad);
        int Qs=(N+1)*stride,Fs=(n+1)*stride;
        if(ns==1){
            mult(p,Qs,T,mix.data(),D,Q.data());
            for(int m=0;m<p;m++){
                const double*b=Q.data()+Qs*m;double*y=F.data()+Fs*m;
                copy_n(b,stride,y);
                mult(n,stride,N,B.data(),b+stride,y+stride);
            }
            if(grad)mult(n,stride,N,DB.data(),Q.data()+stride,DF.data());
        }else{
            mult(p,stride,T,mix.data(),D,F.data(),0,Qs,Fs);
            for(int t=0;t<ns;t++)if(occupied[t]){
                int k=sp[t],l=sp[t+1]-k;
                mult(p,l*stride,T,mix.data(),D+(k+1)*stride,Q.data(),0,Qs);
                for(int i=0;i<n;i++)if(seg[i]==t){
                    for(int m=0;m<p;m++)
                        mult(1,stride,l,B.data()+i*N+k,Q.data()+m*l*stride,F.data()+m*Fs+(i+1)*stride);
                    if(grad)mult(1,stride,l,DB.data()+i*N+k,Q.data(),DF.data()+i*stride);
                }
            }
        }
    }
    void scales(const double*x,bool grad){
        for(int i=0;i<n;i++){
            double h=x[i];double z[6]={1.,h},w[6]={0.,1.};
            for(int t=0;t<4;t++){z[2+t]=log1p(h/zz[t]);w[2+t]=1./(h+zz[t]);}
            for(int f=0;f<M;f++){
                const double* cc=base+((i<e?0:M)+f)*6;
                double a=0.,b=0.;
                for(int t=0;t<6;t++){a+=z[t]*cc[t];b+=w[t]*cc[t];}
                logw[i*M+f]=exp(a);dlogw[i*M+f]=b;
            }
            if(pno){
                double d=(x[nx-1]-1.)/24.,d0=(cen[nd-1]-1.)/24.;
                double f[2]={1.,1.},gh[2]={},gc[2]={};
                for(int t=0;t<pno;t++){
                    const double *r=pole+t*5;
                    double z=h-r[0],b=r[1],a=r[2],u=z+b*d,v=z+b*d0;
                    double D=u*u+a*d*(1.-d),D0=v*v+a*d0*(1.-d0);
                    double Dh=2*u,Dh0=2*v,Dc=2*u*b+a*(1.-2.*d);
                    if(r[4]){D=u;D0=v;Dh=Dh0=1.;Dc=b;}
                    for(int j=r[3]?0:1;j<2;j++){
                        f[j]*=D0/D;
                        gh[j]+=Dh0/D0-Dh/D;
                        gc[j]-=Dc/(D*24.);
                    }
                }
                for(int j=0;j<2;j++){
                    den[2*i+j]=f[j];dg[2*i+j]=gh[j];dch[2*i+j]=gc[j];
                }
            }
        }
    }
    void eval(const double *x,double *r,double *J){
        ++evaluations;
        bool grad=J;
        fill_n(r,R,0.);
        if(grad)fill_n(J,R*nx,0.);
        interpolate(x,grad);scales(x,grad);
        int Fs=(n+1)*stride;
        for(int w=0;w<2*nw;w++){
            int j=pattern[w*2],odd=pattern[w*2+1];
            int b=rows[w/2],end=rows[w/2+1];
            if(b==end)continue;
            for(int t=0;t<=n;t++){
                const int* id=indices+(w*(n+1)+t)*6;
                int a=id[0],ai=id[1],as=id[2],c=id[3],ci=id[4],cs=id[5];
                if(!t&&(a<0||c<0))continue;
                double ar=t?x[a]:1.,av=ai<0?0.:x[ai]*as,cr=t?x[c]:1.,cv=ci<0?0.:x[ci]*cs;
                double fac=t?logw[(t-1)*M+j]:1.,gh=t?dlogw[(t-1)*M+j]:0.,gc=0.;
                if(t&&pno){int k=(t-1)*2+odd;fac*=den[k];gh+=dg[k];gc=dch[k];}
                int offset=t*stride+j*L;
                const double* Z=F.data()+offset;
                double real=ar*cr-av*cv,imag=ar*cv+av*cr;
                for(int k=b;k<end;k++){
                    int u=rows[nw+1+k];int m=u>>1;
                    double s=fac*wt[k]*((w%2&&!(m%2))?-1.:1.);
                    double d=(u%2?imag:real)*s,raw=Z[m];
                    r[k]+=raw*d;
                    if(!J)continue;
                    double *g=J+k;
                    for(int i=0;i<e;i++)g[i*R]+=d*Z[(i+1)*Fs+m];
                    if(nd>e)g[(nx-1)*R]+=d*(Z[nd*Fs+m]+gc*raw);
                    if(!t)continue;
                    g[(t-1)*R]+=d*(DF[offset-stride+m]+gh*raw);
                    double a0=s*raw;
                    if(u%2){
                        g[a*R]+=a0*cv;g[c*R]+=a0*av;
                        if(ai>=0)g[ai*R]+=a0*as*cr;
                        if(ci>=0)g[ci*R]+=a0*cs*ar;
                    }else{
                        g[a*R]+=a0*cr;g[c*R]+=a0*ar;
                        if(ai>=0)g[ai*R]-=a0*as*cv;
                        if(ci>=0)g[ci*R]-=a0*cs*av;
                    }
                }
            }
        }
    }
    int lm(double*x,int steps,int depth,double trust,double adapt,double rtol,double& mu){
        V r(R),J(R*nx),d(nx),G(nx*nx),chol(nx*nx),rhs(nx),g(nx),pred(R),p(nx),attempt(nx),corr(nx),
          best(nx),q(nx),a(nx),tmp(R),z(R);
        VI use(nx);
        int good=0;
        for(int iter=0;iter<steps;iter++){
            eval(x,r.data(),J.data());
            double val=normsq(r);
            if(!isfinite(val)||val<2.e-29*R)break;
            int k=0;
            cblas_dgemv(CblasColMajor,CblasTrans,R,nx,1.,J.data(),R,r.data(),1,0.,g.data(),1);
            for(int i=0;i<nx;i++)if(active[i]&&!(x[i]-lo[i]<1.e-12&&g[i]>0.)&&!(hi[i]-x[i]<1.e-12&&g[i]<0.)){
                const double*b=J.data()+i*R;
                double u=scale[i];
                if(adapt){
                    double s=sqrt(cblas_ddot(R,b,1,b,1))*u;
                    u*=clamp(pow(.07/max(1.e-15,s),adapt),.11,5.);
                }
                d[k]=u;rhs[k]=-g[i]*u;use[k]=i;
                double *t=J.data()+k*R;
                for(int j=0;j<R;j++)t[j]=b[j]*u;
                ++k;
            }
            if(!k)break;
            cblas_dsyrk(CblasColMajor,CblasLower,CblasTrans,k,R,1.,J.data(),R,0.,G.data(),k);
            if(mu<0.)mu=max(1.e-22,min(2.e-4,.001*val));
            bool ok=false;double top=inf;
            char low='L';int one=1,info=0;
            auto run=[&](V& v){
                dpotrs_(&low,&k,&one,chol.data(),&k,v.data(),&k,&info);
            };
            auto step=[&](const V& v,double fac){
                copy_n(x,nx,q.data());
                for(int i=0;i<k;i++){
                    int j=use[i];q[j]=clamp(x[j]+v[i]*d[i]*fac,lo[j],hi[j]);
                    attempt[i]=(q[j]-x[j])/d[i];
                }
            };
            for(int turn=0;turn<20;turn++){
                for(int j=0;j<k;j++){
                    int idx=j*(k+1);
                    copy_n(G.data()+idx,k-j,chol.data()+idx);
                    chol[idx]+=mu;
                }
                dpotrf_(&low,&k,chol.data(),&k,&info);
                if(info){mu=max(mu*10,1.e-20);continue;}
                copy_n(rhs.data(),k,p.data());run(p);
                double l=sqrt(cblas_ddot(k,p.data(),1,p.data(),1));
                if(l>4.*trust&&turn<10){mu*=clamp(l/trust,2.,16.);continue;}
                step(p,min(1.,trust/max(1.e-50,l)));
                pred=r;
                cblas_dgemv(CblasColMajor,CblasNoTrans,R,k,1.,J.data(),R,attempt.data(),1,1.,pred.data(),1);
                double gain=val-normsq(pred);
                if(!(gain>0)){mu*=7;continue;}
                eval(q.data(),z.data(),nullptr);
                best=q;top=normsq(z);
                double last=inf,st=sqrt(cblas_ddot(k,attempt.data(),1,attempt.data(),1));
                for(int j=0;j<depth;j++){
                    if(top<val-.96*gain)break;
                    for(int i=0;i<R;i++)tmp[i]=z[i]-pred[i];
                    double err=normsq(tmp);
                    if(!(err<last*.96)||err<1.e-14*gain)break;
                    last=err;
                    cblas_dgemv(CblasColMajor,CblasTrans,R,k,-1.,J.data(),R,tmp.data(),1,0.,corr.data(),1);
                    run(corr);
                    if(sqrt(cblas_ddot(k,corr.data(),1,corr.data(),1))>max(.1,.94*st))break;
                    for(int i=0;i<k;i++)a[i]=attempt[i]+corr[i];
                    step(a,1.);
                    eval(q.data(),z.data(),nullptr);
                    double score=normsq(z);if(score<top){top=score;best=q;}
                }
                double ratio=(val-top)/gain;
                if(ratio>.0005){
                    copy_n(best.data(),nx,x);ok=true;good++;
                    mu=max(1.e-27,mu*(ratio>.90?.27:ratio>.62?.56:ratio>.25?1.:1.9));
                    break;
                }
                mu*=5.;
            }
            if(!ok||val-top<rtol*val)break;
        }
        return good;
    }
};
}
extern "C" int discrete87(const int* shape,const int** j,const double** a,
                       double*x,int steps,int depth,double trust,double adapt,double rtol,double* mr,double*jac){
    finite87::Problem b(shape,j,a);
    if(steps<=0){b.eval(x,mr,jac);return 0;}
    int k=b.lm(x,steps,depth,trust,adapt,rtol,mr[0]);
    mr[1]=b.evaluations;
    return k;
}
