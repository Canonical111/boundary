// Optional low-memory kernels. These perform index rearrangements only.
// No approximation or change to tensor values. Python equivalents in blockfit.py.
#include <cstdint>
#include <cstring>

extern "C" void swap_pairs(double *dst, const double *src, const int64_t *left,
                             const int64_t *right, const int64_t *rows,
                             int na, int nb, int nc) {
    // At fixed i,k,j, all allowed values of l are contiguous in both layouts.
    for (int i=0; i<na; ++i) {
        const auto row = left+nb*i;
        for (int k=0; k<nc; ++k) {
            double *out = dst+rows[nc*i+k];
            const auto stats = right+4*k;
            for (int j=0; j<nb; ++j) {
                const int64_t x = row[j];
                const auto p = stats+2*(x&1);
                const double *in = src+(x>>1)+p[0];
                const auto len = p[1];
                std::memcpy(out,in,len*sizeof(double));
                out += len;
            }
        }
    }
}

extern "C" void put_matrix(double *dst, const double *a, const int64_t *row,
                             const int64_t *col, int64_t m, int64_t n) {
    for (int i=0; i<m; ++i) {
        double *p = dst+row[i];
        for (int j=0; j<n; ++j)
            p[col[j]]=a[i*n+j];
    }
}

// For Z[(ij),(kl)] = Z[(ji),(lk)] take simultaneous symmetric and
// antisymmetric bases for rows and columns. The primed indices have the
// opposite ordering. Strict pairs are listed before coinciding pairs.
static constexpr double c=0.707106781186547524400844;
extern "C" void exchange_pack(double *plus, double *minus, const double *Z,
                               const int64_t *x, const int64_t *y,
                               const int64_t *yp, int a, int b, int m, int n) {
    const int stride=n+b;
    for (int i=0; i<m; ++i) {
        const auto v=Z+stride*x[i];
        auto p=plus+i*n;
        if (i<a) {
            double *q=minus+b*i;
            for (int j=0; j<b; ++j) {
                double u=v[y[j]], w=v[yp[j]];
                p[j]=u+w;
                q[j]=u-w;
            }
            for (int j=b; j<n; ++j) p[j]=(2*c)*v[y[j]];
        } else {
            for (int j=0; j<b; ++j) p[j]=(2*c)*v[y[j]];
            for (int j=b; j<n; ++j) p[j]=v[y[j]];
        }
    }
}

extern "C" void exchange_unpack(double *Z, const double *plus, const double *minus,
                                 const int64_t *x, const int64_t *xp,
                                 const int64_t *y, const int64_t *yp,
                                 int a, int b, int m, int n) {
    const int stride=n+b;
    for (int i=0; i<m; ++i) {
        double *v=Z+stride*x[i], *vp=Z+stride*xp[i];
        const auto p=plus+i*n;
        if (i<a) {
            const auto q=minus+b*i;
            for (int j=0; j<b; ++j) {
                v[y[j]]=vp[yp[j]]=.5*(p[j]+q[j]);
                vp[y[j]]=v[yp[j]]=.5*(p[j]-q[j]);
            }
            for (int j=b; j<n; ++j) v[y[j]]=vp[y[j]]=c*p[j];
        } else {
            for (int j=0; j<b; ++j) v[y[j]]=v[yp[j]]=c*p[j];
            for (int j=b; j<n; ++j) v[y[j]]=p[j];
        }
    }
}
