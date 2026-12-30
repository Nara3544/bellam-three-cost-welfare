#pragma once
#include "surface.hpp"
namespace fixed {
struct Retry {};
inline double hi_sum(double a,double b){return (I(a)+b).h;}
inline double hi_mul(double a,double b){return (I(a)*b).h;}
inline double lo_sum(double a,double b){return (I(a)+b).l;}
inline double lo_mul(double a,double b){return (I(a)*b).l;}
inline I operator/(I x,double b){return x/I(b);}
inline I operator/(double x,I b){return I(x)/b;}
// c + sum u_i slope_i + [-error,error], |u_i|<=1.
// Geometry uses the same u=(r,A,t,w) throughout one box.
struct Aff {
  I c;
  double error=0;
  std::array<I,4> v={};
  Aff()=default;
  Aff(double c):c(c){}
  Aff(I a):c(a){}
  static Aff axis(I x,int i){
     Aff a(x.mid());a.v[i]=I((x-a.c).mag());return a;
  }
  double ls()const{return v[0].mag()+v[1].mag()+v[2].mag()+v[3].mag();}
  double dev()const{
    double a=hi_sum(v[0].mag(),v[1].mag()),b=hi_sum(v[2].mag(),v[3].mag());
    return hi_sum(hi_sum(a,b),error);
  }
  double size()const{return c.mag()+dev();}
  I bound()const{return c+ball(dev());}
  void check()const{
    if(!(size()<0x1p80&&error>=0))throw Retry{};
  }
  Aff operator-()const{
     Aff a(-c);a.error=error;
     for(int i=0;i<4;i++)a.v[i]=-v[i];
     return a;
  }
  Aff operator+(const Aff&b)const{
    Aff a(c+b.c);a.error=hi_sum(error,b.error);
    for(int i=0;i<4;i++)a.v[i]=v[i]+b.v[i];
    return a;
  }
  Aff operator-(const Aff&b)const{return *this+(-b);}
  Aff operator*(const Aff&b)const{
    Aff a(c*b.c);
    a.error=hi_sum(hi_sum(hi_mul(error,b.c.mag()),hi_mul(c.mag(),b.error)),hi_mul(dev(),b.dev()));
    for(int i=0;i<4;i++)a.v[i]=c*b.v[i]+b.c*v[i];
    return a;
  }
  Aff operator*(double f)const{
    Aff a(c*f);a.error=hi_mul(error,std::abs(f));
    for(int i=0;i<4;i++)a.v[i]=v[i]*f;
    return a;
  }
};
inline Aff operator+(double x,Aff a){return a+Aff(x);}
inline Aff operator-(double x,Aff a){return Aff(x)-a;}
inline Aff operator*(double x,Aff a){return a*x;}
inline Aff operator*(I x,Aff a){return Aff(x)*a;}
inline Aff operator-(I x,Aff a){return Aff(x)-a;}
inline Aff operator+(I x,Aff a){return Aff(x)+a;}
inline Aff rcp(Aff x){
  I r=x.bound();if(r.l<=1.e-9)throw Retry{};
  // 1/x=1/c - (x-c)/c^2 + (x-c)^2/(x c^2).
  I q=inv(x.c);double d=x.dev();
  Aff y=x;y.c=0.;
  return Aff(q+I(0,1)*sq(q*d)/r.l)-y*sq(q);
}
inline Aff operator/(Aff a,Aff b){return a*rcp(b);}
inline Aff operator/(Aff a,double f){return a*Aff(inv(f));}
inline Aff operator/(double a,Aff b){return a*rcp(b);}
inline Aff asq(Aff a){return a*a;}
inline Aff aexp(Aff x){
  I t=x.bound();if(t.l< -4||t.h>4)throw Retry{};
  I y=expI(x.c);
  double d=x.dev();
  x.c=0;
  return y*(1+x)+Aff(I(0,.5)*sq(I(d))*expI(t.h));
}
inline Aff alog(Aff x){
  I t=x.bound();if(t.l<=1.e-9)throw Retry{};
  double d=x.dev();I c=x.c;x.c=0;
  return Aff(logI(c))+x*inv(c)-Aff(I(0,.5)*sq(I(d)/t.l));
}
inline Aff below(Aff a,double b){
   // min(a,b); secant / upper support in the crossing region
   I v=a.bound();
   if(v.l>=b)return Aff(b);
   if(v.h<=b)return a;
   I m=(I(b)-v.l)/(I(v.h)-v.l);
   return (a-v.l)*m+Aff(I(v.l)+I(0,1)*m*(I(v.h)-b));
}
inline Aff above(Aff a,double b){return -below(-a,-b);}
inline Aff smaller(Aff a,Aff b){return b+below(a-b,0);}
inline Aff larger(Aff a,Aff b){return b+above(a-b,0);}
inline Aff used(Aff a,I b){
 // Either of two valid enclosures can be used, including at a nonsmooth point.
 return a.bound().wid()<=1.2*b.wid()?a:Aff(b);
}
struct Form { Aff h,e,f; };
inline Form operator+(Form a,Form b){return {a.h+b.h,a.e+b.e,a.f+b.f};}
inline Form operator-(Form a,Form b){return {a.h-b.h,a.e-b.e,a.f-b.f};}
inline Form operator*(Aff a,Form b){return {a*b.h,a*b.e,a*b.f};}
inline Form flat(Aff a){return {a,a,a};}
inline Form tensor(Aff x,Aff y){return {asq(x),x*y,asq(y)};}
inline Form linear(Triple x){return {x.x,x.g,x.y};}
} // fixed
