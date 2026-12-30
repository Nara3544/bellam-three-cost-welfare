#pragma once
#include "form.hpp"
#include "affine.hpp"
namespace fixed {
inline I deriv_w(const Surface&s,I t,I w){
   bool first=true;I out;
   s.segments(w,s.W,[&](int j,I a,I){
      if(j==1){out=first?I(0):hull(I(0),out);first=false;return;}
      I f=s.W[j]*s.W[j-1]/(s.W[j]-s.W[j-1])/sq(a);
      s.segments(t,s.T,[&](int i,I,I l){
        I slope=s.blend(s.P[i-1][j]-s.P[i-1][j-1],s.P[i][j]-s.P[i][j-1],l)*f;
        out=first?slope:hull(out,slope);first=false;
      });
   });
   need(!first,"width slope");
   return out;
}
inline Aff eval(const Surface&s,I t0,I w0,Aff t,Aff w) {
   double u=t0.mid(),v=w0.mid();
   return Aff(s.value(u,v))+(w-v)*deriv_w(s,u,w0)+(t-u)*s.slope(t0,w0);
}
inline Aff secant(const Surface&s,I t,I w){
   // Constant on each time segment for fixed width. Bound only widths in w.
   I out=unit(t+w);
   return s.slope(hull(t,out),w);
}
inline Aff useful(Aff x, Aff y){
   // compare pointwise lower bounds, favor the one that is tighter near the center
   return (x.c.l-x.error-.32*x.ls()>y.c.l-y.error-.32*y.ls())?x:y;
}
inline Form correction(const Surface&s,const Cell&c,Aff t,Aff w,Aff A,Aff Z,Aff a) {
    I out=unit(c.t+c.w);
    Aff p=eval(s,out,c.w,t+w,w);
    p=used(p,s.value(out,c.w));
    Aff f=secant(s,c.t,c.w).bound().l/A;
    if(c.w.l>.000005&&a.bound().l>1.e-7){
      Aff in=eval(s,c.t,c.w,t,w);
      f=useful((p-in)/a,f);
      I b=s.before(c.t,c.w,c.lim);
      f=useful((p-b.h)/a,f);
    }
    return {p*a/asq(Z),p/Z,f};
}
inline Aff rate_aff(Aff a,I v) {
    Aff f=I(1,2)/12;
    for(int j=11;j>=2;--j)f=I(1)/j+a*f;
    return used(a*f,rate(v));
}
inline Aff log_aff(Aff x,I v){
    if(x.bound().l<=1.e-8)return logI(v);
    return used(alog(x),logI(v));
}
inline Aff inv_aff(Aff x,I v){
    if(x.bound().l<=1.e-8)return inv(v);
    return used(rcp(x),inv(v));
}
inline Aff weight_aff(Aff x,I v){
    if(v.h>.65)return logweight(v);
    Aff s=I(1,3)/16;
    for(int j=15;j>=1;--j)s=I(1)/j+x*s;
    return used(inv_aff(s,inv(logweight(v))),logweight(v));
}
struct Vectors {
 Aff r,A,t,w,q,Z,Q,a,b,s,L,j,pre,post,dL,dH,k;
 Aff xlim,slim,Pl,Ph,nuL,nuH,uL,uH,vol,xi,g0,g1,z;
 Aff H0,H1,lambda,T;
 void init(const Cell&c,const Prefix&l,const Suffix&f){
   r=Aff::axis(c.r,0);A=Aff::axis(c.A,1);t=Aff::axis(c.t,2);w=Aff::axis(c.w,3);
   s=t*A;a=w*A;b=1-a;q=r+s;Z=q+a;Q=r+A;L=(1-t-w)*A;
   if(q.bound().l<=1.e-6||Z.bound().l<=1.e-6||b.bound().l<=.2)throw Retry{};
   Aff rlog=alog(r),qlog=alog(q),Zlog=alog(Z),Qlog=alog(Q);
   pre=used(qlog-rlog,c.logpre);
   post=used(Qlog-Zlog,c.logsuf);
   Aff qi=rcp(q),Zi=rcp(Z);
   j=used(a*Zi,c.del);
   k=l.k;
   Aff F=rate_aff(a,c.a);
   Aff xmin=(Q-q)*F;
   xlim=c.free;
   Aff x=used(smaller(s*F,xlim),imin(c.s*rate(c.a),c.free));
   Aff d0=(1+r)*(aexp(A+xmin)-1)-A;
   dL=used(d0,c.dlo);
   auto maxi=imin(range(.31),c.L);
   Aff vmax=used(smaller(L,range(.31)),maxi);
   Aff xmax=(s+a)*F+L*rate_aff(vmax,maxi);
   // upper: interpolate between verified upper choices only when justified by an affine bound.
   I hard=range(4.36)*c.r;
   I dmax=inc(c.r,c.A,imin(imin(range(.074),range(1.1)-c.A),
            (c.s+c.a)*rate(c.a)+c.L*rate(maxi)));
   if(hard.h<=dmax.l)dH=range(4.36)*r;
   else {
      Aff mm=smaller(xmax,smaller(range(1.1)-A,range(.074)));
      Aff dm=(1+r)*(aexp(A+mm)-1)-A;
      dH=used(smaller(range(4.36)*r,dm),c.dhi);
   }
   Ph=aexp(-s);
   Pl=used(larger(aexp(-s-x),1-s),l.Pl);
   Ph=used(Ph,l.Ph);z=used(1-Pl,l.z);
   nuL=used(1+r-(1+q)*Pl,l.kl);nuH=used(1+r-(1+q)*Ph,l.kh);
   uL=used((s-1+Pl)*qi,l.nl);uH=used((s-1+Ph)*qi,l.nh);
   vol=rcp(1-k*z);
   Aff lo1=pre*logweight(l.k),lo2=Zlog-alog(r+a),lo3=s*qi;
   Aff excess=pre-larger(lo1,larger(lo2,lo3));
   xi=used(excess,l.Rmax);
   g0=used(q*pre-s,l.g0);
   g1=used(q*(pre-xi)-s,l.g1);
   if(c.last)throw Retry{};
   Aff g=L*Zi*rcp(Q);
   H0=used(post+.5*a*g,f.H0);
   I m=imin(imin(range(.31),c.L),root(2*pospart(c.free+c.L*rate(c.a))));
   double top=(m/c.Z).h;
   I h=top;
   I Fmax=top<=.001?range(.501):imin(I(1),(1+h)*(h-logI(1+h))/sq(h));
   H1=used(smaller(L*Zi,post+(m*Fmax)*g),f.H1);
   lambda=f.lower;T=f.T;

 }
};
}

