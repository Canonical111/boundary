// Same real-weight recursion and MPFR as mpbits.cpp. Cache
// Cauchy denominators across each batch, and combine complex conjugate
// terms before the level recurrence. Vacuum uses the regular part.
#include "mpbits.cpp"
#include <array>
#include <algorithm>
#undef D
#undef C
#undef evaluate
using Real=ExactReal;
using Comp=ExactComplex;
using vec=std::vector<Comp>;
using Q=std::array<Real,4>;
constexpr auto rnd=MPFR_RNDN;
struct Half {
    double a,b;
    Half():a(0.),b(0.){}
    Half(double u,double v):a(u),b(v){}
    static Half convert(const Real& z){
        double u=z.x; Real v;mpfr_sub_d(v.x.z,z.x.z,u,rnd);return {u,(double)v.x};
    }
    void addproduct(Half x,Half y){
        const double t=x.a*y.a;
        const double d=std::fma(x.a,y.a,-t)+x.b*y.a+x.a*y.b;
        const double r=a+t,v=r-a;
        const double s=((a-(r-v))+(t-v))+(b+d);
        a=r+s;b=s-(a-r);
    }
};
struct C2{
    Half x,y;
    C2()=default;
    C2(const Comp &w):x(Half::convert(w.x)),y(Half::convert(w.y)){}
};
struct Batch{
    ExactBases b;
    const int N,n;
    std::vector<std::vector<Q>> reduced;
    std::vector<int> end;
    std::vector<double> grid;
    std::vector<C2> values, deriv;
    Batch(double c,int levels,bool even):b(c,levels,even),N(levels),n(b.poles.size()),
        reduced(n),end(levels+1){
        int u=0;
        for(auto&r:b.poles){
            auto& row=reduced[u];row.resize(r.F.size());
            for(int j=0;j<row.size();j++){
                auto &f=r.F[j],&g=r.G[j];
                row[j]={f.x+g.x,g.y-f.y,f.y+g.y,f.x-g.x};
            }
            end[r.k]=++u;
        }
        for(int j=1;j<=N;j++)if(!end[j])end[j]=end[j-1];
    }
    void prepare(int count,const double* h,bool grad){
        if((!grad||deriv.size()==count*n)&&count==grid.size()&&std::equal(grid.begin(),grid.end(),h))return;
        grid.assign(h,h+count);values.resize(count*n);deriv.resize(grad?count*n:0);
        for(int s=0;s<count;s++){
            for(int k=0;k<n;k++){
                auto &r=b.poles[k];
                auto z=(h[s]==0.&&r.k==1)?Comp():(Comp(Real(h[s]))-r.val).inv();
                values[s*n+k]=z.conjugate()*Real(1+r.mirror);
                if(grad)deriv[s*n+k]=(z*z).conjugate()*Real(-1-r.mirror);
            }
        }
    }
    void run(const double* ext,int count,const double*h,double*out,double*diagnostic,double*gradient=nullptr){
        prepare(count,h,gradient!=nullptr);
        Real a(ext[0]),d(ext[1]),e(ext[2]),f(ext[3]);
        auto dx=Comp((a-d)*(a-d)),ex=Comp((e-f)*(e-f));
        auto sx=Comp((a+d-b.d-b.d)*Real(2)),sy=Comp((e+f-b.d-b.d)*Real(2));
        vec B((N+1)*n);
        for(int j=0;j<n;j++){
            auto &r=b.poles[j];Comp v=r.pref;
            for(const auto &L:r.L){
                v=v*(dx+L*(L+sx));
                v=v*(ex+L*(L+sy));
            }
            if(r.k%2)v=v*((d-a)*(e-f));
            B[r.k*n+j]=v;
        }
        Real t;
        auto add=[&](Real &v,const Real &p,const Real &q){
            mpfr_mul(t.x.z,p.x.z,q.x.z,rnd);
            mpfr_add(v.x.z,v.x.z,t.x.z,rnd);
        };
        for(int j=1+b.even;j<=N;j+=1+b.even){
            for(int i=0;i<end[j-1];i++){
                auto&r=b.poles[i];
                auto row=reduced[i].data();
                Comp z;
                auto u=B.data()+(j-r.k)*n;
                for(int l=0;l<end[j-r.k];l++){
                    auto &p=u[l];auto&q=row[l];
                    add(z.x,p.x,q[0]);add(z.x,p.y,q[1]);
                    add(z.y,p.x,q[2]);add(z.y,p.y,q[3]);
                }
                B[j*n+i]=B[r.k*n+i]*z;
            }
        }
        if(diagnostic){
            for(int j=1;j<=N;j++){
                double v=0.;
                for(int k=0;k<end[j];k++)v=std::max(v,std::hypot((double)B[j*n+k].x.x,(double)B[j*n+k].y.x));
                diagnostic[j]=v;
            }
        }
        std::vector<C2> temp(B.size());
        for(int j=1+b.even;j<=N;j+=1+b.even)for(int k=0;k<end[j];k++)temp[j*n+k]=C2(B[j*n+k]);
        for(int part=0;part<(gradient?2:1);part++){
        auto buffer=part?gradient:out;
        std::fill(buffer,buffer+count*(N+1),0.);
        for(int s=0;s<count;s++){
            auto v=(part?deriv:values).data()+s*n;
            double *w=buffer+s*(N+1);w[0]=part?0.:1.;
            for(int j=1+b.even;j<=N;j+=1+b.even){
                Half p,q;
                auto u=temp.data()+j*n;
                for(int k=0;k<end[j];k++){
                    p.addproduct(u[k].x,v[k].x);q.addproduct(u[k].y,v[k].y);
                }
                p.addproduct(q,Half(1.,0.));
                w[j]=p.a;
            }
        }
        }
    }
};
extern "C" void compute_bulk(double c,int N,const double*ext,int count,const double*h,double*out,double*diag,double*gradient){
    bool even=ext[0]==ext[1]||ext[2]==ext[3];
    static thread_local std::unique_ptr<Batch> cache[2];
    auto &s=cache[even];
    if(!s||s->N!=N||s->b.c!=c)s.reset(new Batch(c,N,even));
    s->run(ext,count,h,out,diag,gradient);
}

