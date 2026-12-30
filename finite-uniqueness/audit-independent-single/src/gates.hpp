#pragma once
#include "scalar.hpp"
#include "witness.hpp"
// Continuous suffix weight, needed only as a comparison function
inline I eis(I t){ // sum (-t)^k/(k k!), 0<t<=1.34
 need(t.l>0 && t.h<=1.34,"eis");
 I v(-.004,0);
 for(int i=20;i>=1;--i)v=(-t/i)*(I(1)/i+v);
 return v;
}
inline I hcpoint(double q,double Q){
 if(q>=Q)return 0;
 I x(q),y(Q);return expI(x)*(1+y)*(logI(y/x)+eis(y)-eis(x))-1+expI(x-y);
}
inline I hc(I q,I Q){
 return nonneg({max(0.,hcpoint(q.h,Q.l).l),max(0.,hcpoint(q.l,Q.h).h)});
}
inline I hbound(I q,I Y,I Q,I excessAll,I kbar,I beta, I minStep=0){
 // bound H of a suffix using its weighted mean step <= kbar, max a/q <= beta
 I h=hc(q,Q);
 I tau=1-expI(-Y-excessAll);
 I J=pospart(Y-q*h);
 if(Q.h>1)J=Y;
 // sum a²/[q(q+a)] <= kbar*(1/q0-1/Q)
 I w=I(minStep.l,kbar.h)*(Y/(q*Q));
 I f0=(1-Q)*.5;
 I lo=(I(1)/3*q+f0)*w*I(expI(-Y-excessAll).l,1);
 I hi=(f0+(1+Q)*beta/6+tau*J)*w+(1+beta)*(1+Q)*.5*kbar*logI(1+Y/q);
 if(Q.h>1)hi=(f0+(1+Q)*beta/6+tau*J+(1+beta)*(1+Q)*.5*Q)*w;
 return nonneg(h+I(lo.l,hi.h));
}
inline I firstK(I r,I A,I C,I d,I h,I u,I x){
 I q=r+u, tau=1-expI(-A-x+u);
 I s=I(max(0.,dn(1-tau.h)),1);
 I tmp=q*u/(r+u*s);tmp.high((u/s).h);if(tmp.h>=1)return I(0,1000);
 I e=(A-u-q*(h-1-u/r))/(1-tmp);
 if(!e.cut(pospart(I(0,A.h)-u)))return I(-1);
 I t=u*s/r;
 return h*C*q/((1+r)*(1-u)*(1+e))+(d/r)*(1+u/r)*(1-(e/(1+e))*t*(2+t)/sq(1+t));
}
inline I lastK(I Q,I C,I h,I b,I U,I Dbar){
 // K(1+Q-b)=(1+Q) h(C/(1-b)-1)+U/(Q-b)-Dbar
 return ((1+Q)*h*(C/(1-b)-1)+U/(Q-b)-Dbar)/(1+Q-b);
}
struct Chamber:Domain{
 I u,v,maxa,bet,kbar,Dmax;
 bool band(int n,bool finite, bool init=true){
  Q=r+A;I L=logI(1+A/r);
  I c=expI(L/n);
  I u0(finite?(r*(c-1)).l:0,(A/n).h);
  I v0(finite?(A/n).l:0,min(.32,(Q*(1-inv(c))).h));
  if(init){u=u0;v=v0;}else if(!u.cut(u0)||!v.cut(v0))return false;
  I sek(0,min(v.h,((r+Q)*L/(2*n)).h));
  if(!x.high((A*sek*(.5+v/(3*(1-v)))).h))return false;
  if(finite && !x.low((n*excess(A/n)).l))return false;
  if(!basic())return false;
  maxa=v; bet=u/r;
  kbar=I(0,min(sek.h,(2*x/A).h));
  // sum a²/q+ <= kbar log ; sum a²/[q q+] <= kbar*A/(rQ) (order)
  if(!h.cut(1+hbound(r,A,Q,x,kbar,bet,u)))return false;
  if(Q.h<=1){
   I G=(r-1)*hc(r,Q)+(1+Q)*L-A;
   if(G.h<=0||!K.low(((1+Q+d*h)/G.h).l))return false;
  }
  if(!K.cut(firstK(r,A,C,d,h,u,x)))return false;
  if(Q.l<=v.h|| (v*(1+bet)).h>2)return true;
  I D=2*sq(1+bet)*kbar;
  I D1=D*K*L,D2=D*((d+K*x)*A/(r*Q)+K*A*.5);
  Dmax=I(0,min(D1.h,D2.h));
  I q=Q-v;
  // R at the last prefix
  I P=expI(-A-x)/(1-v);
  I R=K*(q-1)+(d+K*(1-r))*P + K*I(0,(2*x).h)-Dmax*I(0,((A-v)*(r+q)*.5).h);
  if(!R.low(0))return false;
  if(!K.cut(lastK(Q,C,h,v,R,Dmax*.5)))return false;
  return true;
 }
};
inline Chamber start(int m, bool finite){
 Chamber b{}; b.r=I(.0149,.33);b.A=I(.329,.97);b.x=I(0,.25);
 b.K=capK(m); b.m=finite?m:0;
 return b;
}
