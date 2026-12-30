#pragma once
#include "surface.hpp"
namespace fixed {
inline I ratio(I a,I q){
 // a/(q+a), with nonnegative a and positive q
 return pospart(join(I(a.l)/(q.h+I(a.l)),I(a.h)/(q.l+I(a.h))));
}
inline I to_log(double t){
 if(t<=0)return 1;
 if(t>=.0001)return I(t)/ell(t);
 return 1-I(0,1)*t;
}
inline I logweight(I t){
 return join(to_log(t.h),to_log(t.l));
}
inline I rate(I a){
 // chi(a)/a. Remainder term at order 14.
 I r=I(1,2)/15;
 for(int i=14;i>=2;--i)r=I(1)/i+a*r;
 return pospart(a*r);
}
inline I inc(I r,I A,I X){
 // (1+r)exp(A+X)-1-r-A is increasing in all arguments on this box.
 auto f=[](I t,I b,I x){return (1+t)*(expI(b+x)-1)-b;};
 return join(f(r.l,A.l,X.l),f(r.h,A.h,X.h));
}
inline I maxex(I r,I A) {
 auto bound=[](I r,I A){return logI((1+A+range(5.36)*r)/(1+r))-A;};
 return imin(imin(range(.074),range(1.1)-A),join(bound(r.l,A.h),bound(r.h,A.l)));
}
inline I maxA(I r){
 I t=range(1.1);
 for(int i=0;i<4;i++)t=logI((1+range(5.36)*r+t)/(1+r));
 return t;
}

struct Domain {
 I r,A,t,w;
};
struct Cell {
 I r,A,t,w,L,s,a,Z,q,Q,b,del,free,lim,dlo,dhi,k;
 I logpre,logsuf;
 bool last;
 bool load(Domain &u,bool end) {
   last=end;
   r=u.r;A=u.A;t=u.t;w=u.w;
   I Amin=imax(range(.35),imax(range(.315)+.5*r,range(.27)+range(.73)*r));
   if(!A.low(Amin.l)||!A.high(maxA(r.h).h))return false;
   if(!r.high(min(((A-range(.315))*2).h,((A-range(.27))/range(.73)).h)))return false;
   if(!w.high((range(.31)/A).h))return false;
   if(end) {
      if(!w.cut(1-t)||!t.cut(1-w))return false;
   } else {
      if(!w.high(((1-t)*.5).h)||!t.high((1-2*w).h))return false;
   }
   s=pospart(A*t);
   a=pospart(A*w);
   if(!a.high(range(.31).h))return false;
   b=1-a;
   q=r+s;Z=q+a;Q=r+A;
   I tail=pospart(A*(1-t));
   L=end?I(0):pospart(A*(1-t-w));
   if(!end&&!L.low(a.l))return false;
   if(!tail.cut(a+L)||!Z.cut(Q-L)||!q.cut(Q-tail))return false;
   if(!s.cut(A-tail))return false;
   I F=rate(a),xmin=tail*F;
   I mx=maxex(r,A);
   if(mx.h<xmin.l)return false;
   I xmax=imin(mx,(s+a)*F+L*rate(imin(L,range(.31))));
   if(xmax.h<xmin.l)return false;
   xmax=pospart(xmax);
   dlo=inc(r,A,pospart(xmin));
   dhi=imin(inc(r,A,xmax),range(4.36)*r);
   if(!dhi.low(dlo.l)||!dlo.high(dhi.h))return false;
   free=pospart(mx-xmin);
   I maxprev=imin(s,imin(a,root(2*free)));
   lim=imin(t,imin(w,maxprev/A));
   del=ratio(a,q);k=ratio(imin(s,a),r);
   logpre=pospart(logI(1+s/r));logsuf=end?I(0):pospart(logI(1+L/Z));
   u={r,A,t,w};
   return true;
 }
};
struct Prefix {
 I Pl,Ph,kl,kh,nl,nh; // P and K terms at the two prefix-excess endpoints
 I Rmax,k,z,beta,tau,g0,g1,top;
 void init(const Cell&c){
   I s=c.s,r=c.r,q=c.q;
   k=c.k;
   I x=imin(s*rate(c.a),c.free);
   I l=c.logpre;
   I delta=imax(l*logweight(k),imax(logI(1+s/(r+c.a)),s/q));
   Rmax=pospart(l-delta);
   Rmax.high(l.h);
   // g=q*Lambda-s at the endpoints of xi.
   g0=pospart(q*l-s);
   g1=pospart(q*delta-s);
   Pl=imax(1-s,expI(-s-x));Ph=expI(-s);
   z=imin(s,1-Pl);
   z.low(0);
   // nu=(1+r)-(1+q)P.  h=(s-1+P)/q.
   // nu increases in s,r,extra. h increases in s and decreases in extra and r where positive.
   auto nu=[](I r,I s,I x){return (1+r)-(1+r+s)*expI(-s-x);};
   auto h=[](I r,I s,I x){return (s-1+expI(-s-x))/(r+s);};
   kl=imin(s*q,pospart(join(nu(r.l,s.l,x.l),nu(r.h,s.h,x.h))));
   kh=pospart(join(nu(r.l,s.l,0),nu(r.h,s.h,0)));
   nl=pospart(join(h(r.h,s.l,x.h),h(r.l,s.h,x.l)));
   nh=pospart(join(h(r.h,s.l,0),h(r.l,s.h,0)));
   if(s.h<=thr(400).l)beta=range(.48),tau=.5;
   else if(s.h<=thr(630).l)beta=range(.28),tau=.5;
   else if(s.h<=thr(830).l)beta=range(.1),tau=.5;
   else beta=range(.04),tau=.25;
   top=((3*z).h<=2.?2.:2.25);
 }
};
// (G(t)-G(0))/t, with G=(E_g,G_g,H_g).
struct Derivatives {
 Triple start,values[4];
 void init(I z,I d,I T) {
  I poly[3][5]={
#include "coeff.inc"
  };
  Triple c[5];I scale=inv(sq(z));
  for(int i=0;i<5;i++)c[i]={poly[0][i]*scale,poly[1][i]*scale,poly[2][i]};
  start=c[0];I l=inv(1-d*T);I t=T;
  values[0]=c[1];
  values[1]=l*(c[1]+(t/3)*c[2]);
  values[2]=sq(l)*(c[1]+(2*t/3)*c[2]+(sq(t)/3)*c[3]);
  values[3]=cube(l)*(c[1]+t*(c[2]+t*(c[3]+t*c[4])));
 }
};
struct Suffix {
 I H0,H1,lower,T,weight;
 Derivatives geom;
 void init(const Cell&c) {
    I a=c.a,Z=c.Z,Q=c.Q,L=c.L;
    I length=pospart(L-a);
    if(c.last){H0=H1=T=0;lower=1;return;}
    I m=imin(imin(range(.31),L),root(2*pospart(c.free+L*rate(a))));
    double top=(m/Z).h;
    I h=top;
    I f=top<=.001?range(.501):imin(I(1),(1+h)*(h-logI(1+h))/sq(h));
    I g=L/(Z*Q);
    H0=c.logsuf+.5*a*g;
    H1=imin(L/Z,c.logsuf+m*f*g);
    T=imin(length,1-expI(-length-pospart(c.free+L*rate(a))));
    T.low(0);
    lower=length.h<.001?I(1)-.5*length.h:(1-expI(-length.h))/length.h;
    geom.init(Z,c.del,T);
 }
};
} // namespace fixed
