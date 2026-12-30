#pragma once
#include "hessian.hpp"
namespace cert {
struct Env {
 I r,Q,d,C,k,B,A,H,h,X,xi,am,P,P1,Rm,Z0,M0,Ch,ec;
 I baseline(I q)const{
   I pp=pos(q-r);
   auto b=[](I p,I d,I k,I r){return d*expi(-p)+k*(p+(1-r)*(expi(-p)-1));};
   I t=b(pp,d,k,r);
   // B(q) increases if d<=kr at r; support a slightly negative derivative as well
   I lo=b(pp.l,d.l,k.l,r.l);
   I hi=b(pp.h,d.h,k.h,r.h);
   I corr=pos(d-k*r)*(I(pp.h)-pp.l);
   return cut(t,I((lo-corr).l,(hi+corr).h));
 }
 I zeros(I q)const{
    I g=tab.hc(q,Q);
    I z=(g+expi(q-Q)/Q)/(1+Q);
    z.l=max(inv(Q).l,(z-.5*(1+xi)*B/(q*Q)).l);
    return cut(z,I(0,inv(q).h));
 }
 I boundR(I q)const{
   I t=baseline(q);
   I maxb=B*pos(q-r)/A;
   return t+I((-.5*P*pos(sq(q)-sq(r))).l,(k*maxb).h);
 }
 I boundh(I q)const{
   I hc=tab.hc(q,Q);
   return hc+I(0,(ec*B/(q*Q)).h);
 }
 I step(I q)const{
    I len=pos(Q-q);
    double t=min(am.h,len.h);
    if(len.l>0)t=min(t,(B/len).h);
    return I(0,t);
 }
 void init(I r_, I Q_,I k_,I B_,I amax=1){
   r=r_; Q=Q_;k=k_;A=Q-r;
   H=tab.hc(r,Q);B=B_;am=I(0,min(amax.h,root(B).h));
   X=I(0,(B*(.5+am/(3*(1-am)))).h);
   I ss=1+Q;
   I d0=I((expi(I(Q.l)-r.h)*(1+I(r.h))-1-Q.l).l,(expi(I(Q.h)-r.l)*(1+I(r.l))-1-Q.h).h);
   d=d0+(ss+d0)*(expi(X)-1);
   C=ss+d;
   // a/q <= min(amax/q, B/(q(Q-q)));
   // switch at q=Q-B/amax. Use the bound at interior ends.
   double hi=(am/r).h;
   if(am.h>0){
     I tail=Q-B/am.h;
     if(tail.l>0)hi=min(hi,max((B/(r*A)).h,(am/tail).h));
   }
   xi=I(0,hi);
   I total=B/(r*Q);
   I coeff=d+.5*k*pos(B-sq(r));
   I source=2*sq(1+xi)*(coeff*total+.5*k*B);
   P=I(0,(source/(1-xi*B)).h);
   P1=pm(((3*xi*source+3*xi*(1+xi)*B*P)/(1-am*xi*B)).h);
   Rm=boundR(Q);Z0=zeros(r);M0=k-d/r;
   // E= a²/(qz) - S D2 + integral (y-q) g(y)/y dy.
   // D2>=.5a²/z², g(y)<= 1+Q-y, y(z physical)
   I maxM=pos(Q-r*H);
   I maxV=pos(Q-r)*maxM;
   ec=I(0,min((1+maxV).h,(1-.5*ss/(1+xi)+.5*Q*(1+maxM)+maxV).h));
   h=boundh(r);
   Ch=C*h;
   require(am.h<.5&&xi.h<1&&(1-xi*B).l>0&&(1-am*xi*B).l>0,"cap");
   require((k*(1+r)-d).l>=0,"nonnegative W defect");
   require((d*expi(-A)-P*(sq(Q)-sq(r))*.5).l>0,"bootstrap R");
 }
};
struct Mtx {
 I E,G,H;
 I disc()const{return E*H-sq(G);}
 bool good()const{return E.l>0&&H.l>0&&disc().l>0;}
 I norm2(I u,I v)const{
    // x^T M^{-1} x  = u²/E + (v-G u/E)²/(H-G²/E)
    I t=E*H-sq(G);
    I s0=(H*sq(u)-2*G*u*v+E*sq(v))/t;
    I ue=u/E;
    I s1=sq(u)/E+sq(v-G*ue)/(H-sq(G)/E);
    I s2=sq(v)/H+sq(u-G*(v/H))/(E-sq(G)/H);
    I u2=cut(cut(s0,s1),s2); require(!u2.empty(),"empty norm"); return pos(u2);
 }
};
struct Pot{
 double r=.067;
 I damp()const{return .39*inv(sq(I(r)))+4.05*inv(I(r))-6;}
 I val(I x)const{return -.4*inv(sq(x))-4.15*inv(x)+6-26*sq(x)+damp()*power(I(r)/x,7);}
 I slope(I x,I z)const{
   I L=I(r)/x,W=I(r)/z;
   I p=0;
   for(int i=0;i<7;i++)p+=power(L,i)*power(W,6-i);
   return (x+z)*(.4*inv(sq(x)*sq(z))-26)+4.15*inv(x*z)-damp()*(I(r)/(x*z))*p;
 }
 Mtx subtract(I q,I a,I z,const Local&l)const{
    I t=val(z);return {l.E-a*t,l.G-q*t,l.H-sq(q)*slope(q,z)};
 }
};
}
