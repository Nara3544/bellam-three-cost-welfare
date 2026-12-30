#pragma once
#include "linear.hpp"
namespace fine {
struct Params{
 A r,L,Q,d,len,H0,H1,K,B;
 Params(A r_,A L_,I k,I b):r(r_),L(L_),Q(r+L),d((1+r)*expo(L)-1-Q),
  len(natural(Q/r)),K(k),B(b){
  A E=expo(-L);
  A m=(1+Q)*integ(r,Q,1)+E;
  A U=K*(Q-1)+(d+K*(1-r))*E;
  A G=(r-1)*(m-1)+(1+Q)*len-L;
  A u=(Q*(K*G-d*m)-U)/(1+Q);
  H0=m-1+K+u/Q;
  A u1=K*L-d*len-K*(1-E)+d*integ(r,Q,-1);
  H1=len+mass(r,Q)+K+(u1-d)/Q;
 }
 bool bound(I t,I&g,I&h,int mode=0)const{
  A x(t,2);
  A q=t.mid()<.5?Q*expo(-x*len):r*expo((1-x)*len);
  if(q.range().l<=0||2*q.c.h>=3.)return false;
  A l=x*len,I1=integ(q,Q,1),I2=integ(q,Q,2),W=integ(r,q,-1);
  A m=(1+Q)*I1+expo(q-Q),j=1+Q-q*m;
  A Z=m-j,R=expo(2*(q-Q))-2*Z+2*(1+Q)*I2;
  A iq=inverse(q);
  A E=expo(r-q);
  A U=K*(q-1)+(d+K*(1-r))*E;
  A p=K*(1-E)-d*W;
  A U1=(1+q)*p-K*(q-r)+d*(len-l);
  A A1=K-d*iq-p;
  A e=U*iq;
  A f=(d+U1+d*(l-3*I1+2*I2));
  A ht=H1+A1*I1+f*iq*iq;
  A jt=(d*(2*I2-I1)-f*iq)*iq;
  A a=U*(2*R-j);
  A b=(a-B*f)*iq*iq;
  A hh=H0-B*H1+(K-e)*Z-B*A1*I1+b;
  A jj=e*Z+(K+e)*(R-j)-B*d*(2*I2-I1)*iq-b;
  A val=mode?ht:hh;
  A deri=mode?jt:jj;
  h=val.range();
  if(h.l<=0)return false;
  A wide=deri/val;
  g=cap(wide.range(),deri.range()/h);
  return true;
 }
};
}
