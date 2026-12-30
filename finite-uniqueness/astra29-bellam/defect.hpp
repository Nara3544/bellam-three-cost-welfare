#pragma once
#include "gates.hpp"
// omega(b)=int_0^1 t/(1-b(1-t))dt .
// w0=int (1-exp(-at))/a dt, w1=int [ (1-exp(-at))/a - t ]/[1-b(1-t)] dt.
struct Defect {I omega,w0,w1;};
inline Defect coeff(I a,I b){
 need(a.l>0&&a.h<.5&&b.l>0&&b.h<1,"defect input");
 I w0=I(0,1)/9;
 for(int i=8;i>=2;--i)w0=(1-a*w0)/i;
 I om=I(0,(inv(110*(1-b))).h),w=I(-(inv(1320*(1-b))).h,0);
 for(int j=8;j>=0;--j){
  I r=I(1)/((j+1)*(j+2));
  I rem=I(0,1)/(j+8);
  for(int i=7;i>=3;--i)rem=(1-a*rem)/(j+i);
  w=-r*rem+b*w;om=r+b*om;
 }
 return {om,w0,a*w};
}
inline I zeta_c(I q,I Q){return (1+q)*hc(q,Q)-(Q-q);}
inline I quad(I q,I Z,I Q,I a,I hc0,I hc1){
 I mid=q+(2*a)/3;
 I z=zeta_c(mid,Q);
 I dom=hull(q,Z),h=hull(hc0,hc1);
 I e=2*(h+1-(1+Q)/dom)+(1+dom)*h-(Q-dom)+(1+Q)/sq(dom);
 I v=z+sq(a)*e/36;
 I t0=pospart((1+q)*hc0-(Q-q)),t1=pospart((1+Z)*hc1-(Q-Z));
 v.low(t1.l);v.high(t0.h);
 return .5*sq(a)*v;
}
