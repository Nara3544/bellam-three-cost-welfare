#pragma once
#include <cmath>
#include <cfenv>
#include <cstdlib>
#if defined(__FAST_MATH__)
#error "Do not build the verifier with fast-math"
#endif
#include <cstdint>
#include <array>
#include <cstdio>
#include <algorithm>
#include <bit>
#include <utility>
#include <stdexcept>
#include <vector>
#include <limits>
#include <cassert>

namespace cert {
using std::min; using std::max;
static_assert(sizeof(double)==8 && std::numeric_limits<double>::is_iec559);
static_assert(std::numeric_limits<double>::round_style==std::round_to_nearest);
constexpr double convexity=0x1p-8;
constexpr double inf=std::numeric_limits<double>::infinity();
inline void require(bool b, const char* s){ if(!b) throw std::runtime_error(s); }
// Reject nonfinite arithmetic. An unknown interval may be represented by
// [-infinity,infinity] only as the initial operand of an intersection.
inline double up(double x) {
    if(!std::isfinite(x))throw std::overflow_error("non-finite interval operation");
    if(x==0)return std::numeric_limits<double>::denorm_min();
    return std::bit_cast<double>(std::bit_cast<uint64_t>(x)+(x>0?1ull:-1ull));
}
inline double down(double x) {return -up(-x);}
struct Environment {
  Environment(){
    require(std::fegetround()==FE_TONEAREST,"rounding mode");
    volatile double x=std::numeric_limits<double>::denorm_min();
    require(x+x>0 && x*1.0>0 && down(0)<0 && up(0)>0,"subnormal arithmetic");
  }
};
inline const Environment ieee;
struct I {
    double l,h;
    I():l(0),h(0){}
    I(double a):l(a),h(a){}
    I(double a, double b):l(a),h(b){}
    double mid() const {return (l+h)*.5;}
    double width() const {return h-l;}
    double mag() const {return max(std::abs(l),std::abs(h));}
    bool empty() const {return l>h;}
    bool zero() const {return l<=0 && h>=0;}
    bool subset(I b) const {return l>=b.l && h<=b.h;}
};
inline I pad(double x){return I(down(x),up(x));}
inline I pm(double x) {return I(-x,x);}
inline I pos(I x) {return I(max(x.l,0.),max(x.h,0.));}
inline I hull(I x,I y){return I(min(x.l,y.l),max(x.h,y.h));}
inline I cut(I x,I y){return I(max(x.l,y.l),min(x.h,y.h));}
inline I operator+(I x,I y){return I(down(x.l+y.l),up(x.h+y.h));}
inline I operator-(I x,I y){return I(down(x.l-y.h),up(x.h-y.l));}
inline I operator-(I x){return I(-x.h,-x.l);}
inline I operator*(I x,I y){
  if(x.l>=0){
   if(y.l>=0)return I(down(x.l*y.l),up(x.h*y.h));
   if(y.h<=0)return I(down(x.h*y.l),up(x.l*y.h));
   return I(down(x.h*y.l),up(x.h*y.h));
  }
  if(x.h<=0){
   if(y.l>=0)return I(down(x.l*y.h),up(x.h*y.l));
   if(y.h<=0)return I(down(x.h*y.h),up(x.l*y.l));
   return I(down(x.l*y.h),up(x.l*y.l));
  }
  if(y.l>=0)return I(down(x.l*y.h),up(x.h*y.h));
  if(y.h<=0)return I(down(x.h*y.l),up(x.l*y.l));
  return I(down(min(x.l*y.h,x.h*y.l)),up(max(x.l*y.l,x.h*y.h)));
}
inline I sq(I x){
 if(x.l>=0)return I(down(x.l*x.l),up(x.h*x.h));
 if(x.h<=0)return I(down(x.h*x.h),up(x.l*x.l));
 return I(0,up(x.mag()*x.mag()));
}
inline I inv(I y){
 if(y.zero())throw std::runtime_error("division by zero interval");
 return I(down(1/y.h),up(1/y.l));
}
inline I operator/(I x,I y){return x*inv(y);}
inline I operator+=(I &x,I y){return x=x+y;}
inline I operator-=(I &x,I y){return x=x-y;}
inline I operator*=(I &x,I y){return x=x*y;}
inline I operator/=(I &x,I y){return x=x/y;}
inline I root(I x){require(x.l>=0,"sqrt"); return I(max(0.,down(std::sqrt(x.l))),up(std::sqrt(x.h)));}
inline I power(I x,int n){I z(1); for(;n;n>>=1){if(n&1)z*=x;x=sq(x);}return z;}
// |x|<=2, after scaling |x/8|<=1/4. 14th order remainder < 2^(-68).
inline I exp1p(double x) {
 require(std::abs(x)<=2,"exp range");
 I t=I(x)*.125, y=1;
 for(int n=14;n>=1;--n)y=1+t*y/n;
 return sq(sq(sq(y+pm(0x1p-67))));
}
inline I expi(I x) {return I(exp1p(x.l).l,exp1p(x.h).h);}
inline I log1p_pos(double x) {
 require(x>0 && std::isfinite(x),"log range");
 int j;
 double y=std::frexp(x,&j);
 if(y<.75)y*=2,--j;
 I t=(I(y)-1)/(I(y)+1); // |t|<=1/5
 I w=sq(t), b=0;
 for(int n=23;n>=1;n-=2)b=inv(n)+w*b;
 return (2*t*b + pm(0x1p-59))+I(j)*pad(0x1.62e42fefa39efp-1);
}
inline I logi(I x){return I(log1p_pos(x.l).l,log1p_pos(x.h).h);}
// L(x)=sum_{n=1}^{inf}(-x)^n/(n*n!). x in [0,1.6]
inline I EiL(double x) {
 require(x>=0&&x<=1.6,"EiL range");
 I y=0;
 for(int n=23;n>=1;--n)y=(-I(x)/n)*(inv(n)+y);
 return y+pm(0x1p-56);
}
inline void show(I a){std::printf("[%.12g,%.12g] ",a.l,a.h);}
inline void show(const char *s,I a){std::printf("%s ",s);show(a);std::printf("\n");}
inline bool narrow(I &a,I b){a=cut(a,b);return !a.empty();}
}
