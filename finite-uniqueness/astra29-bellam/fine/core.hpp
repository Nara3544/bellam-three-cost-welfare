#pragma once
#include "interval.hpp"
namespace fine {
// Two integrals and the depth-two coefficient of the limiting mass.
// Ei differences are taken through convergent real series.
inline I S(I x){
 need(x.mag()<3.01,"S input");
 I v=ball(.01);
 for(int j=32;j>=1;j--)v=(-x/j)*(I(1)/j+v);
 return v;
}
inline I first(I r,I Q){
 return expI(r)*(logI(Q/r)+S(Q)-S(r));
}
inline I last(I r,I Q){
 return expI(-Q)*(logI(Q/r)+S(-Q)-S(-r));
}
inline I mass2(I r,I L){
 I Q=r+L,A=logI(Q/r),B=A,f=1,p=1,y=0;
 need(L.l>0&&L.h<1.11&&r.l>.017,"mass2 domain");
 for(int i=1;i<=20;i++){
  f=-f/i;p=p*L;
  A=Q*A-p/i;B=p/i-r*B;
  y=y-f*(A-B)/i;
 }
 return y+ball(1.e-16);
}
struct Datum{
 I r,L,Q,K,C,d,M,M2,H0,H1;
 Datum(I r_,I L_,I k):r(r_),L(L_),Q(r+L),K(k),C((1+r)*expI(L)),d(C-1-Q){
  I E=expI(-L),ell=logI(Q/r);
  M=(1+Q)*first(r,Q)+E;M2=mass2(r,L);
  I U=K*(Q-1)+(d+K*(1-r))*E;
  I G=(r-1)*(M-1)+(1+Q)*ell-L;
  I u=(Q*(K*G-d*M)-U)/(1+Q);
  H0=M-1+K+u/Q;
  I u1=K*L-d*ell-K*(1-E)+d*last(r,Q);
  H1=ell+M2+K+(u1-d)/Q;
 }
};
struct Item{I h,hp;};
inline Item operator-(Item x,Item y){return {x.h-y.h,x.hp-y.hp};}
inline Item operator*(I a,Item y){return {a*y.h,a*y.hp};}
inline std::array<Item,2> pair(const Datum&z,I q){
 auto [r,L,Q,K,C,d,M,M2,H0,H1]=z;
 I l=logI(Q/q),I1=first(q,Q),I2=first(2*q,2*Q),W=last(r,q);
 I m=(1+Q)*I1+expI(q-Q),b=1+Q-q*m;
 I r2=2*(1+Q)-2*(1+q)*m+expI(2*(q-Q))+2*(1+Q)*I2;
 I U=K*(q-1)+(d+K*(1-r))*expI(r-q),A=K-U/q;
 I p=K*(1-expI(r-q))-d*W;
 I U1=(1+q)*p-K*(q-r)+d*logI(q/r),A1=K-d/q-p;
 I Mj=m-b,Hj=2*r2-b,hat=l-3*I1+2*I2;
 I Mjp=-b/q+Mj,Hjp=4*(r2-b)+Mj,hatp=4*I2-3*I1;
 I h=H0+A*Mj+U/sq(q)*Hj;
 I ht=H1+A1*I1+(d+U1+d*hat)/sq(q);
 I hp=(U/sq(q)-A)*Mj+A*Mjp+(A/q-2*U/cube(q))*Hj+U/sq(q)*Hjp;
 I htp=(d/sq(q)-A1)*I1+A1*(I1-1/q)+(q*A1+d*hatp)/sq(q)-2*(d+U1+d*hat)/cube(q);
 return {Item{h,hp},Item{ht,htp}};
}
}
