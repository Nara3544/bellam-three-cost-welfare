#pragma once
#include "column.hpp"
#include "projected.hpp"
namespace sweep {
struct Density {
 int n;
 Vec width,C;
 Column col;
 Density(int n0):n(n0),width(n,I(0,5)),C(n,I(0,1)),col(n){}
 bool run(Window&z){
   auto [r,A,K,p,U,V,X,H,G,B,J2,J3]=z.get();
   I Q=r+A,x=p*X,P=expI(-A-x),C0=(1+r)*expI(A+x),beta=p*U/r;
   if(Q.h>1||(A-p*V).l<=0)return true;
   I d=join((1+I(r.l))*(expI(I(A.l)+I(x.l))-1)-A.l,(1+I(r.h))*(expI(I(A.h)+I(x.h))-1)-A.h);
   I ht=1+hc(r,Q)+p*H, h2=1+hbound(r,A,Q,x,p*V,beta,p*U);
   if(!ht.cut(h2))return false;
   I Ch=C0*ht;
   bool disc=(beta*(1-P)+4*p*V/3).h<=1;col.reset();
   Vec slope(n),den(n);
   std::vector<bool> live(n,false);
   auto where=[&](I y){
     int l=max(0,min(n-1,int((y*n).l))),h=max(0,min(n-1,int((y*n).h)));
     return std::pair<int,int>(l,h);
   };
   for(int i=0;i<n;i++){
     I g=I(i,i+1)/n;
     if(i>0){if(!g.low((p*U/A).l))continue;}
     else if((A*g).h<(p*U).l)g=0;
     if(!g.high((1-p*V/A).h))continue;
     I v0=A*g,q=r+v0;
     I w=width[i];
     if(!w.cut(I(U.l,V.h)))return false;
     if(!w.low((V*q/(Q-p*V)).l)||!w.high((U*q/r).h))continue;
     I u=p*w,Z=q+u;
     I cc(0,1);
     I ww=I(w.l,V.h);
     ww.high((w*(1+u/q)).h);
     auto [l,j]=where(g+u/A);
     if(!ww.cut(I(width[l].l,width[j].h)))ww=I(w.l,V.h);
     I v=p*ww,E=Z+v;
     I rem=A*(1-g)-u-v;
     I foot=g+u/A;
     int top=where(foot).second;
     if((A*(1-g)-u).h<0)continue;
     bool last=(1-g).meets(p*V/A);
     if((A*(1-g)-u-p*V).h<0){if(!last)continue;rem=I(-1);}
     I R,D;col.local(i,top,q,Z,w,v0,p,r,A,K,x,d,disc,R,D);
     if(rem.h<0&&!last)continue;
     if(rem.h>=0){
       I row=pos(rem);
       I h=hbound(E,row,Q,x,p*V,beta,p*U);
       I m=pos(row-E*h),tau=pos(1-expI(-row-x));
       if(Q.h<=1)m.high(pos(row-E*hc(E,Q)).h);
       I T(0,(tau*m).h);
       if(!T.cut(second(E,row,Q,x,p*V,beta,hc(E,Q))))T=I(0,(tau*m).h);
       if(h.h>0&&!T.low((sq(m)/h.h).l))T.l=0;
       I T3(0,(tau*T).h);if(m.h>0&&!T3.low((sq(T)/m.h).l))T3.l=0;
       Pair pair{q,Z,u,v,R,D,K,Ch,h,m,T};
       I beta0(0,min(beta.h,(u/q).h));
       I xi(0,min(beta0.h,(v/Z).h));
       if(!(u/q).meets(beta0)||!(v/Z).meets(xi)||!project_pair(pair,cc,T3,I(0,tau.h),beta0,xi))cc=I(0,1);
     }else cc=0;
     if(last)cc.l=0;
     C[i]=cc;
     // Power interpolation between left nodes. Its log-slope is constant.
     I bet=pos(u/q);
     I del=join(I(bet.l)/(1+I(bet.l)),I(bet.h)/(1+I(bet.h)));
     auto phi=[](I d){
       I rem((I(1)/7).l,(I(1)/(7*(1-d))).h);
       for(int k=6;k>=1;k--)rem=I(1)/k+d*rem;
       return rem;
     };
     I h0((cc*q/Z).l,cc.h);
     h0.cut(cc*phi(cc*del)/phi(del));
     // Twice the per-unit-length deficit of the normalized integral.
     // Start from the chord, then bound the integrated second derivative.
     I f0=join(inv(cube(1+bet*.5)),(1+inv(sq(1+bet)))*.5);
     I g0=cc/Z+h0*(1+h0)*bet*f0/(6*q);
     g0.high((h0/q).h);
     for(int j=i;j<=top;j++){
       slope[j]=live[j]?hull(slope[j],h0):h0;
       den[j]=live[j]?hull(den[j],g0):g0;live[j]=true;
     }
   }
   if(!col.finish(r,A))return false;
   I dx=A/n,M0=0;
   Vec a(n+1),b(n+1),mult(n);
   for(int j=0;j<n;j++){
     if(!live[j])return false;
     I f=expI(slope[j]*logI(1+dx/(r+j*dx)));
     mult[j]=f;
     a[j+1]=join(f*a[j]+dx,f*(a[j]+dx));
     M0=M0+den[j]*dx;
   }
   if(!M0.high(((1+beta)*logI(1+A/r)).h))return false;
   I norm=1-p*M0*.5;
   if(norm.l<=0)return true;
   for(int j=n-1;j>=0;j--){
     I f=inv(mult[j]);
     b[j]=join(f*(b[j+1]+dx),f*b[j+1]+dx);
   }
   if(!z.U.cut(b[0]/norm)||!z.V.cut(a[n]/norm)||!z.order())return false;
   for(int j=0;j<n;j++)if(!width[j].cut(join(a[j]+b[j],a[j+1]+b[j+1])/norm))return false;
   for(int j=1;j<n;j++)if(!width[j].low(width[j-1].l))return false;
   for(int j=n-1;j>0;j--)if(!width[j-1].high(width[j].h))return false;
   return true;
 }
};
}
