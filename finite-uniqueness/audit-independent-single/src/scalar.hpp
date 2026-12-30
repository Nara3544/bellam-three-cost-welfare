#pragma once
#include "interval.hpp"
// r, A, x=sum excess, K obey the scalar conditions of an active minimizing staircase.
struct Domain{
 I r,A,x,K,Q,C,d,h; double m; // m: exact count, or 0 if the count is unspecified
 bool basic(){
  Q=r+A;
  if(m>0&&!x.low((A*A/(2*m)).l))return false;
  if(!x.high(2.))return false; I es=expI(A+x);
  C=(1+r)*es; d=(1+r)*(es-1)-A;
  if(!d.low(((1+I(r.l))*(expI(A.l+I(x.l))-1)-A.l).l))return false;
  if(!d.high((K*r).h))return false;
  I s2=2*x; // S2 lower using maximum hazard
  double cap=min(.9,root(s2).h);double min2=max(m>0?(sq(A)/m).l:0.,(s2/(1+I(cap)*2/(3*(1-I(cap))))).l);
  I lr=logI(1+A/r);
  I hr=lr+I(min2)/(2*sq(Q));
  I add=(sq(A)-min2)/4;
  I conv=sq(A)/4-r*A*.5+sq(r)*lr*.5;
  add=I(min(add.l,conv.l),min(add.h,conv.h));if(!add.low(0))return false;
  I Gu=A+add; 
  if((C+d*(hr+add/Q)-K*Gu).l>0)return false;
  if(!x.high((logPoint(((K*Gu-d*(hr+add/Q))/(1+r)).h)-A).h))return false;
  if(!x.high((logI(1+(K*r+A)/(1+r))-A).h))return false;
  h=I((1+hr).l,1e5);
  if(!h.high(((K*Gu-1-Q)/d).h))return false;
  if(!K.low(((C+d*(hr+add/Q))/Gu).l))return false;
  return true;
 }
};
