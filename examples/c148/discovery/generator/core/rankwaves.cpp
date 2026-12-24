// Contractions and first derivatives for scalar entries per direction.
// The data are samples of a channel table on an equally spaced P grid.
// The boundary window changes at a grid point. A degree-nine polynomial
// and its derivative come from the same ten samples. No extrapolation.
#include <cmath>
#include <vector>
#include <algorithm>
namespace {
constexpr int K=10;
inline void rule(double t,double d,double* l,double* g){
    for(int j=0;j<K;j++){
        double h=1.,v=0.,den=1.;
        for(int i=0;i<K;i++){
            if(i==j)continue;
            double a=t-i;
            v=a*v+h;h*=a;den*=j-i;
        }
        l[j]=h/den;g[j]=d*v/den;
    }
}
}
extern "C" int rankwaves(int n,int width,int nw,int nr,int ngrid,
    const int* offsets,const int* coeff,const int* terms,const int* loc,
    double lo,double invstep,const double* V,const double* tab,
    double* out,double* J){
    for(int i=0;i<n;++i){
        auto x=V+i*width;
        double t=(x[0]-lo)*invstep;
        if(!std::isfinite(t)||t<-.00001||t>ngrid-1+.00001)return 1;
        int j0=std::min(ngrid-K,std::max(0,int(t)-K/2+1));
        double L[K],G[K];
        rule(t-j0,invstep,L,G);
        auto idx=loc+i*width;
        int ih=idx[0];
        double* dh=J&&ih>=0?J+ih*nr:nullptr;
        for(int b=0;b<2;++b){
            auto T=tab+(2*j0+b)*nr;
            auto entries=terms+((coeff[i]*2+b)*nw)*3;
            for(int w=0;w<nw;++w,entries+=3){
                int sgn=entries[2];
                if(!sgn)continue;
                int a=entries[0],c=entries[1];
                double u=x[c]*sgn,v=x[a]*sgn,y=x[a]*u;
                double* du=J&&idx[a]>=0?J+idx[a]*nr:nullptr;
                double* dv=J&&idx[c]>=0?J+idx[c]*nr:nullptr;
                int start=offsets[w],stop=offsets[w+1];
                for(int r=start;r<stop;++r){
                    double s=0.,g=0.;
                    for(int j=0;j<K;j++){
                        double z=T[2*nr*j+r];
                        s+=z*L[j];g+=z*G[j];
                    }
                    out[r]+=s*y;
                    if(J){
                        if(dh)dh[r]+=g*y;
                        if(du)du[r]+=s*u;
                        if(dv)dv[r]+=s*v;
                    }
                }
            }
        }
    }
    return 0;
}
