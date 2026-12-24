// Value-only version for external interpolation. The coefficient of
// level j changes by (-1)^j on reversing one of the external pairs.
// Reuse each expensive recursion for all equivalent orderings.
// Check against moments_mpfr including the separate orientation.
#include "../core/mpbits.cpp"
#include <array>
#include <map>
#include <algorithm>
extern "C" void moments_values(double c,int L,int N,int nr,int n, const int *assign,
        const double *ext,const double *h,double *F){
    using Id=std::array<int,4>;
    std::map<Id,std::vector<std::pair<int,int>>> group;
    for(int m=0;m<nr;m++){
        Id a;std::copy(assign+4*m,assign+4*m+4,a.begin());
        int s=1;
        for(int i:{0,2})if(a[i]>a[i+1]){std::swap(a[i],a[i+1]);s=-s;}
        if(std::make_pair(a[0],a[1])>std::make_pair(a[2],a[3])){
            std::swap(a[0],a[2]);std::swap(a[1],a[3]);
        }
        group[a].emplace_back(m,s);
    }
    std::vector<double> coef(n*(N+1)),norm(L);
    const double d=(c-1)/24,twopi=6.283185307179586,lnq=-0.36900393135001197;
    for(const auto& block:group){
        auto first=block.second.front();
        auto ix=assign+4*first.first;
        double a[4]={ext[ix[0]],ext[ix[1]],ext[ix[2]],ext[ix[3]]};
        evaluate_mpfr(c,N,a,n,h,coef.data(),nullptr);
        for(auto index:block.second){
            int m=index.first,sign=index.second*first.second;
            auto r=assign+4*m;
            double A=2*(ext[r[0]]+ext[r[1]]+ext[r[2]]+ext[r[3]])-6*d;
            const double Anorm=std::max(A,1.0);
            norm[0]=1.;
            for(int j=1;j<L;j++)norm[j]=norm[j-1]*std::sqrt(j/(Anorm+j-1));
            for(int u=0;u<n;u++){
                double *p=F+(m*n+u)*L;
                std::fill(p,p+L,0.);
                const double base=std::exp(lnq*h[u]);
                for(int k=0;k<=N;k++){
                    double t=coef[(N+1)*u+k];
                    if(t==0.)continue;
                    if(k%2)t*=sign;
                    double x=twopi*(h[u]-d+k),q=t*base,old=0.;
                    for(int j=0;j<L;j++){
                        p[j]+=q*norm[j];
                        double b1=A+2*j-x,b2=A+j-1;
                        double next=(b1*q-b2*old)/(j+1);
                        old=q;q=next;
                    }
                }
            }
        }
    }
}
