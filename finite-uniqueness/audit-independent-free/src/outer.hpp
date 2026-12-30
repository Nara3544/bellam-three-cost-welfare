#pragma once
#include "bound.hpp"
namespace cert {
inline I tightened_B(const Domain &D){
 // Λ(Q)= (C0 H + Bc(Q)/Q²)/2 at upper endpoint. 
 I beta=D.beta;
 I lam=(D.C0*D.H+D.K*((D.Q-1+beta/expi(D.Q))/sq(D.Q)))*.5;
 return pos(-D.F/lam);
}
struct Caps{
 Box box{{2,0},{2,0}};
 I B{1,0},k{6,0},a1{1,0},am{1,0},d{1,0},h{5,0},ratio{2,0},C{2,0},A{2,0};
 long n=0;I band{1,0},cur{1,0};
 void add(Box b,I Bmax,I ki,I a,I al,const Env &e,I eD,I eh){
   box.r=hull(box.r,b.r);box.Q=hull(box.Q,b.Q);
   B=hull(B,Bmax);k=hull(k,ki);a1=hull(a1,a);am=hull(am,al);d=hull(d,eD);
   h=hull(h,eh);C=hull(C,1+b.Q+eD);A=hull(A,e.A);ratio=hull(ratio,e.xi);band=hull(band,b.r-.25*(b.Q-.64));cur=hull(cur,b.r-.20*(b.Q-.64));n++;
 }
 void print()const{
   printf("boxes %ld\n",n);
   for(auto t:{std::make_pair("r",box.r),{"Q",box.Q},{"A",A},{"B",B},{"k",k},{"C",C},{"d",d},{"h",h},{"a1",a1},{"am",am},{"ratio",ratio},{"r25",band},{"r20",cur}})show(t.first,t.second);
 }
};
inline bool restrict_large(const Domain &D,int m,I Bmax,Caps &result) {
 I r=D.r,Q=D.Q,S=D.S,A=D.A,k=I(4.0378,D.K.h);
 I am=I(0,root(Bmax).h),a1=I(0,(A/m).h);
 I B=I(0,Bmax.h);
 I d=D.d0+D.C0*(expi(I(0,(B*(.5+am/(3*(1-am)))).h))-1);
 I C=S+d;
 // Easy necessary conditions, including just J0 and d.
 if(!narrow(k,I((d/r).l,D.K.h)))return false;
 if(((k-d/r)*D.g-C*D.H*r/(1+r)).h<0)return false; // MODEL (8)

 Env e;e.init(r,Q,k,B);
 I h=e.h;
 if(!narrow(h,I(D.H.l,(D.H+(-D.F)/d).h)))return false;
 for(int pass=0;pass<4;++pass){
   if(!narrow(d,D.d0+D.C0*(expi(I(0,(B*(.5+am/(3*(1-am)))).h))-1)))return false;
   C=S+d;
   // First-rank FOC. The higher atoms of mu1 have total first moment M1.
   I z=r+a1;
   I h1=e.boundh(z),M1=pos(Q-z*h1);
   I tcap=pos(1-expi(-A-I(0,(B*(.5+am/(3*(1-am)))).h)));
   I rhs=k*(1+M1)-C*h*z/((1+r)*(1-a1))-d*z*M1/sq(z-a1*I(0,tcap.h));
   if(!narrow(a1,rhs*sq(r)/d-r))return false;
   if(!narrow(d,rhs*sq(r)/(r+a1)))return false;
   // Last rank FOC. R_m and the all-argument sup curvature.
   I delta=e.Rm/(Q*S)-e.P/(2*S);
   I jm=k-delta-(C-1)*h;
   if(tcap.h<=.5){
     // M_i: K+(q-r)L at non-root <= k+P if xi<=.5.
     require(e.xi.h<=.5,"xi last");
     I v=(1+e.xi)*.5*r*(d+.5*k*B)*(inv(sq(r))-inv(sq(Q)));
     I mv=(v+.5*k*r*logi(Q/r))/A;
     // a/(q+a) <= log(1+a/q)
     I tot=C*h/(1-am)+(k+e.P)*(h-1)+mv;
     if(!narrow(jm,I(0,(B*tot/A).h)))return false;
   }
   I last=Q-am;
   I c=C*h/(1-am)+e.boundR(last)/(last*Q)-am*e.P/(2*Q);
   if(!narrow(am,jm/c))return false;
   if(!narrow(h,(k-delta-am*c)/(C-1)))return false;
   if(!narrow(d,(k-delta-am*c)/h-Q))return false;
   if(!narrow(k,am*c+delta+(C-1)*h))return false;
 }
 result.add({r,Q},B,k,a1,am,e,d,h);
 return true;
}
}
