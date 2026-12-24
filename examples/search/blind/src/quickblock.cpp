// DD residue recurrence. Group pair reversals, reuse Cauchy factors and
// contract only values. For proposal generation and local derivatives.
// All claims about retained solutions use a separate MPFR evaluation.
#include "coeff.cpp"
#include <algorithm>
#include <array>
#include <map>
using std::vector;
using Word=std::array<int,4>;
struct Cache: Bases {
    vector<int> last;
    vector<vector<std::array<D,4>>> fg;
    vector<C> tab;
    vector<double> grid;
    Cache(double charge,int depth,bool parity): Bases(charge,depth,parity),last(N+1),fg(poles.size()){
        int i=0;
        for(auto&r:poles) {
            for(int j=0;j<(int)r.F.size();++j){
                auto f=r.F[j], g=r.G[j];
                fg[i].push_back({f.x+g.x,g.y-f.y,f.y+g.y,f.x-g.x});
            }
            last[r.k]=++i;
        }
        for(int j=1;j<=N;++j)if(!last[j])last[j]=last[j-1];
    }
    void setup(const double*h,int n){
        if(n==(int)grid.size()&&std::equal(grid.begin(),grid.end(),h))return;
        grid.assign(h,h+n);tab.resize(n*poles.size());
        for(int i=0;i<(int)poles.size();++i){
            auto&r=poles[i];
            for(int j=0;j<n;++j){
                C s=(!h[j]&&r.k==1)?C():(C(h[j])-r.val).inv();
                tab[i*n+j]=s*D(1+r.mirror);
            }
        }
    }
    void values(double a,double b,double e,double f,int n,vector<double>&out){
        const int stride=poles.size();
        D x=D(a)-D(b),y=D(e)-D(f);
        D u=(D(a)+D(b)-d-d)*D(2),v=(D(e)+D(f)-d-d)*D(2);
        D s=x*x,t=y*y,sign=-x*y;
        vector<C> B((N+1)*stride),R(stride);
        int i=0;
        for(auto&r:poles) {
            C z=r.pref;
            for(auto L:r.L) z=z*(C(s)+L*(L+C(u)))*(C(t)+L*(L+C(v)));
            if(r.k%2)z=z*sign;
            B[r.k*stride+i]=R[i]=z;++i;
        }
        std::fill(out.begin(),out.end(),0.);
        std::fill_n(out.begin(),n,1.);
        vector<D> sum(n);
        for(int j=1+even;j<=N;j+=1+even){
            C *cur=B.data()+stride*j;
            for(int k=0;k<last[j];++k){
                int rem=j-poles[k].k;if(!rem)break;
                C z;auto F=fg[k].data();auto A=B.data()+stride*rem;
                for(int l=0;l<last[rem];++l){
                    z.x=z.x+(F[l][0]*A[l].x+F[l][1]*A[l].y);
                    z.y=z.y+(F[l][2]*A[l].x+F[l][3]*A[l].y);
                }
                cur[k]=R[k]*z;
            }
            std::fill(sum.begin(),sum.end(),D());
            for(int k=0;k<last[j];++k){
                auto z=cur[k];const C *p=tab.data()+k*n;
                for(int i=0;i<n;++i)sum[i]=sum[i]+(z.x*p[i].x-z.y*p[i].y);
            }
            for(int i=0;i<n;++i)out[j*n+i]=sum[i].x;
        }
    }
};
extern "C" void blocks(double c,int N,int L,int nr,int n, const int* words,
                       const double *ext, const double*h, double *out){
    static thread_local std::unique_ptr<Cache> cache[2];
    std::map<Word,vector<std::pair<int,int>>> grouped;
    for(int i=0;i<nr;++i){
        Word w;std::copy_n(words+4*i,4,w.begin());
        int s=1;
        for(int m:{0,2})if(w[m]>w[m+1]){std::swap(w[m],w[m+1]);s=-s;}
        if(std::make_pair(w[0],w[1])>std::make_pair(w[2],w[3])){
            std::swap(w[0],w[2]);std::swap(w[1],w[3]);
        }
        grouped[w].push_back({i,s});
    }
    vector<double>coef(n*(N+1)),norm(L),common(n);
    const double d=(c-1)/24;
    for(int i=0;i<n;++i)common[i]=std::exp(-.36900393135001197*h[i]);
    for(auto&kv:grouped){
        auto w=kv.first;
        double a=ext[w[0]],b=ext[w[1]],e=ext[w[2]],f=ext[w[3]];
        bool even=a==b||e==f;
        auto& S=cache[even];
        if(!S||S->c!=c||S->N!=N)S.reset(new Cache(c,N,even));
        S->setup(h,n);
        S->values(a,b,e,f,n,coef);
        double A=2*(a+b+e+f)-6*d,an=std::max(1.,A);
        norm[0]=1.;
        for(int j=1;j<L;++j)norm[j]=norm[j-1]*std::sqrt(j/(an+j-1));
        for(auto hit:kv.second)for(int i=0;i<n;++i){
            double *r=out+L*(hit.first*n+i);
            std::fill_n(r,L,0.);
            for(int k=0;k<=N;k+=1+even){
                double z=coef[k*n+i]*common[i]*(k%2?hit.second:1.);
                const double x=6.283185307179586*(h[i]+k-d);
                double prev=0.;
                for(int j=0;j<L;++j){
                    r[j]+=z*norm[j];
                    double next=((A+2*j-x)*z-(A+j-1)*prev)/(j+1);
                    prev=z;z=next;
                }
            }
        }
    }
}
