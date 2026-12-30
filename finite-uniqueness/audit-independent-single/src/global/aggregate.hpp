#pragma once
#include "gates.hpp"
// Necessary conditions for a stationary staircase.  All quantities are enclosures.
// The two signs of equality are never replaced by a stationarity test at a midpoint.
namespace allstation {
enum Position { first, last, middle };
using Tuple=std::array<I,6>;     // r, A, t, u, v, H  (A=M below, t=max a_i)
struct Bounds {
 I X{0,2},K{1,120400},b,CoverK;
};
inline I chi2(double x){return x==0?I(.5):excessPoint(x)/sq(I(x));}

// low=0 before order, low=2 with both orders, low=m when the count is exact.
inline bool reduce(Tuple& a,Bounds& out,Position pos,int low=0,bool exact=false){
 auto& [r,M,t,u,v,h]=a;
 if(!r.high(root(M).h)||!r.high(root(cube(M)).h)||!t.high(M.h))return false;
 I z=0;
 for(int j=0;j<2;j++){
  if(pos==first){if(!t.cut(u))return false;u=t;}
  if(pos==last){if(!t.cut(v))return false;v=t;}
  if(!u.high(t.h)||!v.high(t.h)||!t.low(max(u.l,v.l)))return false;
  if(pos==middle)z=t;
  if(!u.high((M-v-z).h)||!v.high((M-u-z).h))return false;
  if(pos==middle&&!t.high((M-u-v).h))return false;
  if(!M.low((u+v+z).l))return false;
  if(low&&!u.high((M/low).h))return false;
 }
 I Q=r+M,Z=r+u,D=r+pospart(M-v),Y=pospart(M-u),N=pospart(M-v),B=pospart(M-u-v);
 I Lg=logI(1+M/r);
 if(low){
  need(pos==last&&low>=2,"orders");
  if(!t.high((Q*(1-expI(-Lg/low))).h)||!v.cut(t)||!u.low((r*v/D).l))return false;
 }
 // Width moments and the logarithm of the product.
 I s2=sq(u)+sq(v)+sq(z)+I(0,1)*sq(pospart(M-u-v-z));
 if(!s2.high((sq(u)+sq(v)+t*B).h)||!s2.high((M*t).h))return false;
 if(low&&!s2.high((M*(r+Q)*Lg/(2*low)).h))return false;
 if(exact&&!s2.low((sq(M)/low).l))return false;
 I rat=s2/M;
 double xmin=(.5+rat/3+sq(rat)/4).l, xmax=chi2(t.h).h;
 if(xmin>xmax)return false;
 I X=s2*I(xmin,xmax);
 if(!X.low((excess(u)+excess(v)+excess(z)).l)||!X.cut(out.X))return false;
 I P=expI(-M-X),C=(1+r)/P,d=C-1-Q;
 if(!d.low(((1+I(r.l))*(expI(I(M.l)+X.l)-1)-M.l).l))return false;
 I G=M+I(0,1)*pospart((sq(M)-s2)/4);
 if(!G.high((M+sq(M)/4-r*M*.5+sq(r)*Lg*.5).h))return false;
 if(!G.high((M+u*Y+sq(Y)/4).h))return false;
 I sn=pospart(sq(N)-s2+sq(v));
 if(!G.high((M+sn/4+v*sn/(2*D)).h))return false;

 // hr = sum a_i/q_{i-1}. e=E_1, e0=E_0.  h denotes H, without the root.
 I hr=u/r+v/D+logI(1+B/Z)+I(0,1)*B*t/(Z*D);
 if(!hr.low((Lg+s2/(2*sq(Q))).l)||!hr.high((M/r).h))return false;
 I e(0,Y.h),e0(0,M.h),sig(min(1.,(P/(1-u)).l),1);
 I Su=u/(r+u*sig),al=Z*Su;
 if(!e.high((Y*(1-Z/Q)).h)||!e0.high((M-r*hr).h))return false;
 if(!h.low(hr.l)||!h.high((hr*(1+e0)).h)||!h.high((M/r).h))return false;
 if(!h.high(((Y-e)/Z+u/r+Su*e).h))return false;
 I s=G*(inv(P)-1+d/2);
 if(!h.high(((s+root(sq(s)+4*d*G*(inv(P)+C/2)))/(2*d)).h))return false;
 I b(0,r.h),K=out.K,f(0,1000),tau=d/C;
 if(!tau.cut(1-(1+M/(1+r))*P))return false;
 for(int j=0;j<3;j++){
  if(!e0.cut(M-r*h)||!e.high(e0.h))return false;
  if(al.h<1&&!e.cut((Y-Z*(h-u/r))/(1-al)))return false;
  I Hs=(Y-e)/Z;
  if(!Hs.low((hr-u/r).l)||!h.cut(Hs+u/r+Su*e))return false;
  if(!G.high((M+N*e).h)||!G.low((M+u*e).l))return false;
  if(!h.low((hr+pospart(G-M)/Q).l)||!h.high((hr+pospart(G-M)/r).h))return false;
  if((r-h*(1-(1+M)*P)).l>0)return false;
  I psi=inv(inv(tau)+h),theta=inv(d+C/h);
  I Cf=G*(1+(1+Q)*theta);
  if(!b.cut(G*psi)||!K.cut((C+d*h)/G)||!f.cut((1+h)/K)||!f.cut(Cf/C))return false;
  if(!b.cut(d/K)||!K.cut(d/b))return false;
  I L=G*(1+M*theta)/(1+r);
  if(!L.cut(C*f/(1+r)-h/K))return false;

  // The inverse-square moment in (C1). Separate first stage and last root.
  I U=u/sq(r)+u*e/sq(r+u*sig)+v/sq(D);
  I Ul=U+B/(Z*D)+pospart(G-M-u*e)/sq(Q);
  I Uh=U+pospart(Hs-v/D)/Z;
  if(Ul.l>Uh.h)return false;
  U=I(Ul.l,Uh.h);
  if(!U.low((sq(h)/G).l)||!U.high((h/r).h)||!U.low((M/(r*Q)).l))return false;
  double mass=max(1.e-11,(G-u-v).h);
  if(!U.low((u/sq(r)+v/sq(D)+sq(pospart(h-u/r-v/D))/mass).l))return false;
  I rate=sq(M/Q)/2;
  if(!U.low((L/b).l)||!U.high(((L+rate*pospart(G-u*(1+e)))/b).h))return false;
  if((b*U-L-(G-2*r*h+sq(r)*U)/2).l>0)return false;
  if(!U.cut(((1+M*theta)/(1+r)+I(0,rate.h)*pospart(1-u*(1+e)/G))/psi))return false;
  if(!h.high(root(G*U).h))return false;
  if(!r.low(root(u/U).l)||!D.low(root(v/U).l)||!D.low((v/h).l))return false;
  if(!r.low((M/(U*Q)).l)||!r.low(b.l))return false;
  if(!u.high((sq(r)*U).h)||!u.high((sq(r)*(1+e)/b-r).h))return false;
  if(!Z.cut(r+u)||!D.cut(r+N))return false;

  // Last width (C6), and maximum width (C5).
  I k0=(1-v)*(1-b/D+pospart(N-1+P/(1-v))*pospart(1-b/r)/D);
  I k1=(1-v)*(1-b/D+sn/(2*D));
  I lst=G*(1+(Q+v)*theta);
  if(!lst.cut(G+(Q+v)*h/K)||lst.l>k1.h||lst.h<k0.l||k0.l>k1.h)return false;
  if(pos!=last&&t.l>=.19){
   I smax=(G*(1+(Q+t)*theta))/(1-t);
   if(pos==middle&&u.l>pospart(M-t-v).h)return false;
   I pr=pos==first?I(0):I(u.l,pospart(M-t-v).h);
   I zt=r+pr+t;
   double top=max(1.,(((1+t)*pr+b/zt)/zt).h);
   if((b-(1+t)*sq(r+t)).h<=0)top=min(top,(1+t).h);
   if((1+top*(M-t)-pr*(I(top)-.5)-b/(r+pr)).h<smax.l)return false;
  }
  if(!h.cut((I(k0.l,k1.h)-G)*K/(Q+v)))return false;
  // The first width at fixed Z. Include the nonroot part of the suffix.
  I zeta=sq(r/(r+u*sig));
  I lhs=Cf*Z/((1+r)*(1-u)*(1+e))+b*Z/sq(r)*(1-e/(1+e)*(1-zeta));
  if(!lhs.has(1.))return false;
  if(!b.cut(sq(r)*((1+e)/Z-Cf/((1+r)*(1-u)))/(1+e*zeta)))return false;
  if(!u.high((sq(r)*(1+e)/(b*(1+e*zeta))-r).h))return false;
  if(!e.cut(Z*(Cf/((1+r)*(1-u))+b/sq(r)*(1+e*zeta))-1))return false;
  if(!K.cut(Z*(C*(1+h)/((1+r)*(1-u))+d/sq(r)*(1+e*zeta))/(1+e)))return false;
 }
 out={X,K,b,C/K};
 return true;
}
}
