// Optional MPFR C++ descendant coefficient backend. Fixed precision,
// inline storage via the public MPFR custom interface. No shared global
// setting of precision. The last conversion is at the Laguerre transform.
#include <cstddef>
#include <cmath>
#include <cstring>
#include <gmp.h>
#include <mpfr.h>
#ifndef QBS_BITS
#define QBS_BITS 352
#endif
struct ExactDigits {
    mp_limb_t buf[(QBS_BITS+GMP_NUMB_BITS-1)/GMP_NUMB_BITS];
    mpfr_t z;
    ExactDigits(){
        mpfr_custom_init(buf,QBS_BITS);
        mpfr_custom_init_set(z,MPFR_ZERO_KIND,0,QBS_BITS,buf);
    }
    ExactDigits(const ExactDigits& a):ExactDigits(){mpfr_set(z,a.z,MPFR_RNDN);}
    ExactDigits& operator=(const ExactDigits& a){
        if(this!=&a)mpfr_set(z,a.z,MPFR_RNDN);
        return *this;
    }
    operator double() const { return mpfr_get_d(z,MPFR_RNDN); }
};
struct ExactReal {
    ExactDigits x;
    ExactReal() = default;
    ExactReal(double a){mpfr_set_d(x.z,a,MPFR_RNDN);}
    ExactReal(double a,double b):ExactReal(a){mpfr_add_d(x.z,x.z,b,MPFR_RNDN);}
    ExactReal operator-() const{
        ExactReal t;
        mpfr_neg(t.x.z,x.z,MPFR_RNDN);
        return t;
    }
    ExactReal operator+(const ExactReal& q) const{
        ExactReal t;
        mpfr_add(t.x.z,x.z,q.x.z,MPFR_RNDN);
        return t;
    }
    ExactReal operator-(const ExactReal& q) const{
        ExactReal t;
        mpfr_sub(t.x.z,x.z,q.x.z,MPFR_RNDN);
        return t;
    }
    ExactReal operator*(const ExactReal& q) const{
        ExactReal t;
        mpfr_mul(t.x.z,x.z,q.x.z,MPFR_RNDN);
        return t;
    }
    ExactReal inv() const{
        ExactReal t;
        mpfr_ui_div(t.x.z,1,x.z,MPFR_RNDN);
        return t;
    }
    ExactReal root() const{
        ExactReal t;
        mpfr_sqrt(t.x.z,x.z,MPFR_RNDN);
        return t;
    }
};
#define EXTENDED_REAL
#define D ExactReal
#define C ExactComplex
#define Pole ExactPole
#define Bases ExactBases
#define evaluate evaluate_mpfr
#define momentsdd moments_mpfr
#include "higher.cpp"
extern "C" int qbs_precision(){return QBS_BITS;}
