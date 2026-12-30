#pragma once
#include "flow.hpp"
#include "affine.hpp"
namespace cert {
// At a feasible point, H'=H-S/x, H_Q=(H+exp(x-Q)/Q)/S.
inline AF analyticH(const AF &x,const AF&Q,I range){
 I S=1+Q.c,H=tab.hc(x.c,Q.c);
 I Hq=H-S/x.c,HQ=(H+expi(x.c-Q.c)/Q.c)/S;
 AF y=Hq*x+HQ*Q;y.c=H;
 I xx=hull(x.c,x.range()),qy=hull(Q.c,Q.range());
 I sr=1+qy,hh=tab.hc(xx,qy);
 I g=sr-xx*hh,tx=expi(xx-qy),b=(hh+tx/qy)/sr;
 I hxx=(sr-xx*g)/sq(xx),hxq=b-inv(xx),hqq=-tx/sq(qy);
 y.e+=.5*hxx*sq(x.t)+hxq*x.t*Q.t+.5*hqq*sq(Q.t);
 y.t=range-y.c;
 return y;
}
inline AF phij(const AF &x){
 // phi(x) = int (1-s)/(1+x s); derivative -(s-s^2)/(1+x s)^2.
 // Monotone derivative by convexity, bound via a transformed expansion
 auto d=[](I x){
   if(x.l>1e-3)return (logi(1+x)-2*x*phi(x))/sq(x);
   return I((I(-1)/6).l,(-I(1)/6+x/6).h);
 };
 I lo=hull(x.c,x.range());
 return rescal(x,phi(x.c),d(x.c),I(0,(I(1)/12).h),phi(lo));
}
inline AF xa(const AF &x){
 I y=hull(x.c,x.range());
 return rescal(x,xdef(x.c),x.c/(1-x.c),.5*inv(sq(1-y)),xdef(x.range()));
}
inline AF expdef(const AF &x){
 // f(a)=(exp(-a)-1+a)/a^2
 auto f=[](I t){
    I z=1;
    for(int j=9;j>=3;j--)z=1-t*z/j;
    return .5*z+I(0,(power(t,8)/3628800).h);
 };
 I u=x.c;
 I v=-I(1)/6+u/12-sq(u)/40+power(u,3)/180-power(u,4)/1008+I(0,(power(u,5)/6720).h);
 return rescal(x,f(u),v,I(0,(I(1)/24).h),f(x.range()));
}
}
