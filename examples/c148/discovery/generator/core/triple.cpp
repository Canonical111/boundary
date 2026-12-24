// Triple-component expansions, rounded to binary64 after the meromorphic
// recurrence. Tighter arithmetic for alternating large-disparity words.
#include <cmath>
#define EXTENDED_REAL
#define D Triple
#define C ComplexTriple
#define Pole TriplePole
#define Bases TripleBases
#define evaluate evaluate3
#define momentsdd moments3
struct Triple {
  double x,y,z;
  Triple(double a=0, double b=0, double c=0): x(a),y(b),z(c) {}
  static double add(double a,double b,double &e){
    double s=a+b,v=s-a;
    e=(a-(s-v))+(b-v);
    return s;
  }
  static Triple ren(double a,double b,double c){
    double t,u,v;
    b=add(b,c,t);
    a=add(a,b,u);
    b=add(u,t,v);
    if(!a)return {b,v,0.};
    return {a,b,v};
  }
  Triple operator-()const{return {-x,-y,-z};}
  Triple operator+(Triple b)const{
    double s,t,u;
    double m=add(x,b.x,s);
    double n=add(y,b.y,t);
    n=add(s,n,u);
    return ren(m,n,(z+b.z)+(t+u));
  }
  Triple operator-(Triple b)const{return *this+(-b);}
  Triple operator*(Triple b)const{
    double p=x*b.x,e=std::fma(x,b.x,-p);
    double q=x*b.y,f=std::fma(x,b.y,-q);
    double r=y*b.x,g=std::fma(y,b.x,-r);
    double i,j;
    double t=add(e,q,i);t=add(t,r,j);
    return ren(p,t,((x*b.z+z*b.x)+y*b.y)+((f+g)+(i+j)));
  }
  Triple inv()const{
    double b=1./x;
    double c=(std::fma(-x,b,1.)-y*b)*b;
    Triple t=ren(b,c,0.);
    Triple r=Triple(1.)-(*this)*t;
    return t+Triple(r.x*b);
  }
  Triple root()const{
    double r=std::sqrt(x);
    Triple t=ren(r,(std::fma(-r,r,x)+y)/(2*r),0.);
    return t+Triple(((*this)-t*t).x/(2*r));
  }
};
#include "higher.cpp"
