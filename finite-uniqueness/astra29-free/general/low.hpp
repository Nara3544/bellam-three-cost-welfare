#pragma once
#include "arithmetic.hpp"
// Bounds for the low block of an attaining seller.  See INACTIVE.md.
namespace low {
using namespace cert;
inline I maxval(I a,I b){return {max(a.l,b.l),max(a.h,b.h)};}
inline I minval(I a,I b){return {min(a.l,b.l),min(a.h,b.h)};}
inline I capped(I a,double b){return {min(a.l,b),min(a.h,b)};}
struct Regime{int N;I cap;};
const Regime regimes[]={{7,I(45437)/10000},{11,I(4433)/1000},{23,I(4313)/1000},{0,I(4181)/1000}};
struct Growth{
  I C, A, gap, Aleft;
  Growth(I t,int N){
    C=expi(t);
    auto value=[&](double u){return N?(1-expi(-I(u)/N))*N:I(u);};
    Aleft=value(t.l);
    I Aright=value(t.h);
    A={Aleft.l,Aright.h};
    // exp(t)-1-A(t) is increasing.  Pair the two intervals at
    // each endpoint before taking the lower or upper bound.
    gap={(I(C.l)-1-Aleft).l,(I(C.h)-1-Aright).h};
  }
};
// For F(u)=(1+r-(1+3r)/u)_+ up to 3, tail thereafter.
struct Dual{
  double v,b,r,tail=1;
  I peak(){
    if(b<=1)return 0;
    I a=1+I(r),d=1+3*I(r),nu=v;
    I x=capped(2*d*nu/(a*nu+d),min(b,3.));
    I z=pos(a-d/x)*pos(nu/x-1);
    if(b>3)z=maxval(z,tail*(nu/3-1));
    return z;
  }
  // Integral of (F(u) - lambda*u/(v-u))_+.  The two pieces
  // are evaluated separately, at points v>=b>=1, r>=0.
  I excess(double lambda){
    require(v>=b && b>=1 && r>=0 && lambda>=0 && tail>0 && tail<=1,"low integral");
    I a=1+I(r), d=1+3*I(r), L=lambda,nu=v;
    I ans;
    I disc=sq(a*nu-d)-4*d*nu*L;
    if(disc.h>=0 && (a*nu-d).h>0){
      I s=root(pos(disc));
      I l=maxval(1,(a*nu+d-s)/(2*(a+L)));
      I h=capped((a*nu+d+s)/(2*(a+L)),min(b,3.));
      if(h.h>l.l){
        // Evaluate using the exact roots, enlarged only by
        // interval arithmetic. The integral is 0 if clipped empty.
        I z=(a+L)*(h-l)-d*logi(h/l);
        if(lambda>0){
          if((nu-h).l<=0 || (nu-l).l<=0)return I(0,b);
          z+=L*nu*logi((nu-h)/(nu-l));
        }
        ans=pos(z);
      }
    }
    if(b>3){
      I h=capped(nu*tail/(I(tail)+L),b);
      if(h.h>3){
        I z=(I(tail)+L)*(h-3);
        if(lambda>0){
          if((nu-h).l<=0)return I(0,b);
          z+=L*nu*logi((nu-h)/(nu-3));
        }
        ans+=pos(z);
      }
    }
    require(ans.h>=0,"negative positive part");
    return ans;
  }
  // Heuristic choice only.  Any finite lambda>=0 is valid.
  double choose(double M) const {
    if(b<=1 || M<=0)return 0;
    double a=1+r,d=1+3*r;
    double lo=0,hi=v;
    for(int i=0;i<13;i++){
      double z=(hi+lo)*.5, disc=(a*v-d)*(a*v-d)-4*d*v*z;
      double y=0;
      auto mass=[&](double x,double t){
        if(t<=x)return 0.;
        if(t>=v)return 1e100;
        return v*std::log((v-x)/(v-t))-(t-x);
      };
      if(disc>0 && a*v>d){
        double s=std::sqrt(disc);
        y+=mass((a*v+d-s)/(2*(a+z)),min(min(b,3.),(a*v+d+s)/(2*(a+z))));
      }
      if(b>3)y+=mass(3,min(b,v*tail/(tail+z)));
      if(y>M)lo=z;else hi=z;
    }
    return (lo+hi)*.5;
  }
};
}

