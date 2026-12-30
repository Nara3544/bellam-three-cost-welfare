#pragma once
#include "gates.hpp"
struct Pair{
 I q,Z,u,v,U,D,K,Ch,H,M,T;
 // H=nu(1), M=nu(t), T=nu(t^2)
 bool moment(I& b,I& ci,I t){
  if(U.l<=0)return true;
  I s=1-t,Q=q+u+v;
  I mt=pospart(M-T),ms=pospart(H-M),mss=pospart(ms-mt);
  I h=u*t+v*s;h.cut({u.l,v.h});
  I c=q*Z/U, k=K*c,e=D*c*.5;
  I beta=u/q,xi=v/Z;
  I x=u*(1-v)*s, y=u*(1-v*s);
  I Af=inv(1+beta*(1-v)*s),B=inv(1+(1-u)*xi*s);
  I Rx=1-x*(q+x*.5)*D/U;
  I L=Af*B*Rx-h*e*B/Z;
  I L0=1-u*e/Z;
  I Zx=1+beta*(t+v*s)*Af;
  I Ry=1-y*(q+y*.5)*D/U;
  I Yf=inv(1+beta*(1-v*s));
  I Ly=Yf*B*Ry-v*s*e*B/Z;
  I J=k-v*s*Ly, V=inv(1+xi*s);
  I Y=Ry*Yf*(1+beta*v*s*Yf); // = (qZ/(q+y)^2) Ry
  I N=L-h*B/Z*(L+e);
  I F=T*B*(L+e)-(mt+v*mss)*Zx*(L+e)-Z*mss*L
       +mt*V*((1+xi*t*V)*J-v*(Y-t*N));
  // Even when t(t-s) changes sign, each weight integrated here is nonnegative.
  I G=k*ms+T*L-(mt+ms*Q+u*mt)*L+ms*h*e+(1-u)*mt*2*e
       -(mt+v*mss)*beta*Af*(h+t)*(L+e)
       +mt*xi*B*(h-t)*(L+e)+mt*xi*V*(J-u*v*s*(Y-N));
  I diff=mt*(-(q+2*u+v+sq(u)*(t+v*s)*Af/q)*L)+sq(v)*s*mt*B/Z*L
        +k*ms+(mt+v*mss)*(1-sq(u)*t*Af/q)*e+(ms*h+sq(v)*s*mt*B/Z)*e-T*e+(1-u)*mt*2*e
        +mt*V*((xi*s*(1+xi)*V-1)*J+v*(1-u*xi*s)*(Y-N)+v*s*N);
  if(!diff.cut(G-F))return false;
  I A=c*Ch/((1-u)*(1-v));
  I num=L0+e+F,den=A+L0+G;
  if(den.l>0){
   I rr=num/den;
   if(!rr.cut(1+(e-A-diff)/den))return false;
   I al=A+diff-e;
   if(!num.low(0)||!al.low(0))return false;
   if(num.l>0&&!rr.low((I(num.l)/(I(num.l)+al.h)).l))return false;
   if(al.l>0&&!rr.high((I(num.h)/(I(num.h)+al.l)).h))return false;
   if(!ci.cut(rr)||!b.cut(ci/Z))return false;
  }
  return true;
 }
};
