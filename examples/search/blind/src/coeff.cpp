// Accelerated version of the generic real-weight recursion in ../accurate.py.
// Double-double arithmetic, then conversion to binary64 at the kernel boundary.
// Specific to real c and positive primary weights. Validate with GMP at high N.
#include <cstddef>
#include <cmath>
#include <vector>
#include <memory>
#ifndef EXTENDED_REAL
struct D {
  double x,y;
  D(double a=0, double b=0): x(a),y(b) {}
  static D ren(double a,double b){double z=a+b;return {z,b-(z-a)};}
  D operator-()const{return {-x,-y};}
  D operator+(D b)const{
    double s=x+b.x,v=s-x,e=(x-(s-v))+(b.x-v);
    return ren(s,e+(y+b.y));
  }
  D operator-(D b)const{return *this+(-b);}
  D operator*(D b)const{
    double p=x*b.x,e=std::fma(x,b.x,-p);
    return ren(p,e+(x*b.y+y*b.x));
  }
  D inv()const{
    double r=1/x;
    return ren(r,(std::fma(-x,r,1.)-y*r)*r);
  }
  D root()const{
    double r=std::sqrt(x);
    return ren(r,(std::fma(-r,r,x)+y)/ (2*r));
  }
};
#endif
struct C {
  D x,y;
  C(D a=0,D b=0): x(a),y(b) {}
  C operator+(C b)const{return {x+b.x,y+b.y};}
  C operator-(C b)const{return {x-b.x,y-b.y};}
  C operator*(C b)const{return {x*b.x-y*b.y,x*b.y+y*b.x};}
  C operator*(D b)const{return {x*b,y*b};}
  C inv()const{return conjugate()*(x*x+y*y).inv();}
  C conjugate()const{return {x,-y};}
};
struct Pole{
  int k; bool mirror; C val,pref;std::vector<C>L,F,G;
};
struct Bases {
  double c; int N; bool even;D d;
  std::vector<Pole> poles;
  Bases(double c_,int N_,bool ev):c(c_),N(N_),even(ev),d((D(c)-D(1))*D(24).inv()){
    D re=d.root(),im=(D(1)-d).root();
    auto lam=[&](int i,int j){return C(re*D((i+j)*0.5),im*D((i-j)*0.5));};
    D q(0.691422692220356,0.0);
    // Exact 16*exp(-pi) calculated via a convergent expansion at -pi/16.
    D t(1.),arg=D(-3.141592653589793,-1.2246467991473532e-16)*D(.0625);
    q=t;for(int z=1;z<=30;z++){t=t*arg*D(z).inv();q=q+t;}
    for(int z=0;z<4;z++)q=q*q;
    q=q*D(16);
    D qk(.5);
    for(int k=1;k<=N;k++){
      qk=qk*q;
      if(even&&(k%2))continue;
      for(int n=1;n*n<=k;n++){
        if(k%n)continue;
        int m=k/n;
        C z=lam(m,n);
        Pole r{k,m!=n,k==1?C():C(d)-z*z,C(qk)};
        for(int i=1-m;i<=m;i++)for(int j=1-n;j<=n;j++){
          C v=lam(i,j);
          if((i||j)&&(i!=m||j!=n))r.pref=r.pref*(v*D(2)).inv();
          if((i+m)%2&&(j+n)%2&&(i>0||(!i&&j>0)))r.L.push_back(v*v);
        }
        poles.push_back(r);
      }
    }
    for(auto &r:poles)for(auto &u:poles)if(r.k+u.k<=N){
      C v=r.val+C(D(r.k));r.F.push_back((v-u.val).inv());
      r.G.push_back(u.mirror?(v-u.val.conjugate()).inv():C());
    }
  }
  void eval(const double* ext,int count,const double* hs,double*out,double*grad){
    const int stride=poles.size();
    D a(ext[0]),b(ext[1]),e(ext[2]),f(ext[3]);
    std::vector<C>B((N+1)*stride),R;
    std::vector<int> end(N+1,0);
    int s=0;
    for(auto&r:poles){
      C v=r.pref;
      for(auto L:r.L){
        v=v*(C((a-b)*(a-b))+L*(L+C((a+b-d-d)*D(2))));
        v=v*(C((e-f)*(e-f))+L*(L+C((e+f-d-d)*D(2))));
      }
      if(r.k%2)v=v*((b-a)*(e-f));
      R.push_back(v);B[r.k*stride+s]=v;s++;end[r.k]=s;
    }
    for(int j=1;j<=N;j++)if(!end[j])end[j]=end[j-1];
    for(int j=1+even;j<=N;j+=1+even){
      for(int i=0;i<end[j];i++){
        auto&r=poles[i];if(r.k==j)break;
        C sum;
        for(int l=0;l<end[j-r.k];l++){
          C z=B[(j-r.k)*stride+l];
          sum=sum+(r.F[l]*z+r.G[l]*z.conjugate());
        }
        B[j*stride+i]=R[i]*sum;
      }
    }
    std::vector<C>A(stride),Derv(stride);
    for(int h=0;h<count;h++){
      for(int i=0;i<stride;i++){
        auto &r=poles[i];
        C z=(!hs[h]&&r.k==1)?C():(C(D(hs[h]))-r.val).inv(); 
        A[i]=z*D(1+r.mirror);
        if(grad)Derv[i]=(A[i]*z)*D(-1.);
      }
      int row=h*(N+1);
      out[row]=1;
      if(grad)grad[row]=0;
      for(int j=1;j<=N;j++){
        D t,u;
        if(!even||!(j%2))for(int i=0;i<end[j];i++){
          C z=B[j*stride+i];
          t=t+(z.x*A[i].x-z.y*A[i].y);
          if(grad)u=u+(z.x*Derv[i].x-z.y*Derv[i].y);
        }
        out[row+j]=t.x;
        if(grad)grad[row+j]=u.x;
      }
    }
  }
};
extern "C" void evaluate(double c,int N,const double*ext,int count,const double*hs,double*out,double*grad){
  bool even=ext[0]==ext[1]||ext[2]==ext[3];
  static thread_local std::unique_ptr<Bases> cache[2];
  auto& r=cache[even];
  if(!r||r->c!=c||r->N!=N)r.reset(new Bases(c,N,even));
  r->eval(ext,count,hs,out,grad);
}
