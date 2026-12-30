#pragma once
#include "second.hpp"
namespace sweep {
inline bool quick(Window&z,int iter=2){
 if(!z.basic())return false;
 auto [r,A,K,p,U,V,X,H,G,B,J2,J3]=z.get();
 I Q=r+A,T=Q-p*V,u=p*U,v=p*V,beta=u/r,x=p*X;
 if(Q.h>1.33||A.h>1||(A-v).l<=0)return true;
 I h=1+hc(r,Q);
 I ht=1+hbound(r,A,Q,x,v,beta,u);
 if(p.l>0&&!z.H.cut((ht-h)/p))return false;
 I L=logI(1+A/r),Gc=(r-1)*(h-1)+(1+Q)*L-A;
 I d=join((1+I(r.l))*(expI(I(A.l)+x.l)-1)-A.l,(1+I(r.h))*(expI(I(A.h)+x.h)-1)-A.h);
 if(Gc.h<A.l||!z.K.cut((1+Q+d*ht)/I(A.l,Gc.h)))return false;
 if(!z.K.cut(firstK(r,A,(1+r)*expI(A+x),d,ht,u,x)))return false;
 // The first stationarity condition is monotone in u at its lower bound.
 I emax=pos(A-u-(r+u)*hc(r+u,Q));
 if(!emax.high((A-u).h))return false;
 I lead=ht*expI(A+x)*(r+u)/((1-u)*(1+I(emax.h)));
 I frac=(1-I(emax.h)/(1+beta))/(1+I(emax.h));
 I dr=join((1+I(1)/I(r.h))*(expI(I(A.l)+x.l)-1-A.l)+A.l,
           (1+I(1)/I(r.l))*(expI(I(A.h)+x.h)-1-A.h)+A.h);
 if(!z.K.low((lead+dr*(1+beta*frac)).l))return false;
 if(p.l>0&&!z.U.high((r*((K-lead)/dr-1)/(p*frac)).h))return false;
 I s=I(0,min({V.h,(2*X/A).h,((r+Q)*L*.5).h}));
 I tau=pos(1-expI(-A-x)),E=pos(A-r*(h-1)),Z=pos(h-1-E);
 I F=(1-Q)*.5+(1+Q)*beta/6+tau*E;
 if(!z.H.high((s*(pos(F)*A/(r*Q)+(1+beta)*(1+Q)*.5*L)).h))return false;
 if(!z.G.high((s*.5*((1+beta)*(F+(1+Q)*Q*.5)*A+E+v*Z)).h))return false;
 I w=HH(r,T,false),l=logI(T/r);
 I f0=-T*.5;
 I f1=f0+T*beta/6+tau*(A-v);
 I f=join(f0,f1+sq(T)*.5);
 I h0=join(f0*s*(A-v)/(r*T),pos(f1)*s*(A-v)/(r*T)+(1+beta)*T*.5*s*l);
 I g0=s*.5*((1+beta)*f*(A-v)+I(0,(1-w+T*l+v*(w-1)).h));
 if(!z.B.cut(d*h0+K*g0))return false;
 I h1=hbound(r+u,A-u,Q,x,v,beta,u),e1=pos(A-u-(r+u)*h1);
 if(h1.h>0&&!z.J2.low((sq(e1)/h1.h).l))return false;
 if(e1.h>0&&!z.J3.low((sq(z.J2)/e1.h).l))return false;
 return root2(z)&&z.possible(iter);
}
}
