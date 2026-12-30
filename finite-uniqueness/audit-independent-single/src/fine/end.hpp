#pragma once
#include "linear.hpp"
namespace fine {
struct Hess {A rr,rq,qq;};
inline Hess end(A r,A L,I k,I beta,bool major){
 A K(k),B(beta),Q=r+L,P=expo(L),E=expo(-L),C=(1+r)*P,d=C-1-Q;
 A l=natural(Q/r),s=integ(r,Q,1),v=integ(r,Q,-1),Z=mass(r,Q);
 A m=(1+Q)*s+E,t=1+l+Z;
 A mq=s+E/Q,mr=m-(1+Q)/r;
 A mmq=-E/(Q*Q),mmr=mr+(1+Q)/(r*r),mrq=mq-1/r;
 A tr=-(1+l-s)/r,tq=(1+l-v)/Q;
 A ttr=(s-tr)/r,ttq=(v-tq)/Q,trq=(E-1)/(r*Q);
 A gq=(r-1)*mq+l+1/Q,ggq=(r-1)*mmq+1/Q-1/(Q*Q);
 A yq=2+(E-1-r)/Q,yyq=(1+r-(1+Q)*E)/(Q*Q);
 auto combine=[&](A x,A y){return major?y:x-B*y;};
 A w=combine(m,t),wr=combine(mr,tr),wq=combine(mq,tq);
 A wrr=combine(mmr,ttr),wqq=combine(mmq,ttq),wrq=combine(mrq,trq);
 A p=combine(gq,yq),pp=combine(ggq,yyq),s0=major?A(1):1-B;
 A dr=-r*P,dq=C-1,dt=d-K*r;
 A fr=dr*w+dt*wr,fq=s0+dq*w+d*wq-K*p;
 A frr=(r-1)*P*w+(2*dr-K)*wr+dt*wrr;
 A frq=dr*(w+wq)+dq*wr+dt*wrq;
 A fqq=C*w+2*dq*wq+d*wqq-K*pp;
 return {frr+(fr+fq)/(1+r),frq,fqq};
}
}
