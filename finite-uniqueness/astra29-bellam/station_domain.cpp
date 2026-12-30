// Common starting region for stationary points with odds <= 91/20.
// The comparison H >= H_c below is valid even before ordering the steps.
#include "gates.hpp"
struct Initial {
 bool large;
 I K=I(91)/20;
 long count=0,leaves=0,continuous=0;
 int deep=0;
 bool done(I r,I A){
  if(!large&&r.l>=.0151&&r.h<=.3299&&A.l>=.3301&&A.h<=.9699)return true;
  double cutoff=.3199;
  if(large&&A.h<cutoff)return true;
  I X=large?excessPoint(cutoff):I(0);
  I Q=r+A,C=(1+r)*expI(A+X),d=(1+I(r.l))*(expI(I(A.l)+X)-1)-A.l;
  if((d-K*r).l>0)return true;
  I L=logI(1+A/r);
  I J=sq(A)/4-r*A*.5+sq(r)*L*.5;
  if((C+d*(L+J/Q)-K*(A+J)).l>0)return true;
  if(Q.h<1.33&&A.h<=1){
   I Hc=hc(r,Q),Gc=(r-1)*Hc+(1+Q)*L-A;
   if((1+Q+d*(1+Hc)-K*Gc).l>0){++continuous;return true;}
  }
  return false;
 }
 void visit(I r,I A,int k){
  ++count;deep=max(deep,k);
  if(done(r,A)){++leaves;return;}
  if(k>=55){r.print();A.print();fail("stationary region not resolved");}
  if(3*r.wid()>A.wid()){
   visit({r.l,r.mid()},A,k+1);visit({r.mid(),r.h},A,k+1);
  }else{
   visit(r,{A.l,A.mid()},k+1);visit(r,{A.mid(),A.h},k+1);
  }
 }
};
int main(){
 envcheck();
 for(bool big:{false,true}){
  Initial d{big};
  d.visit({.002,12},{.15,1.75},0);
  need(d.count+1==2*d.leaves,"region cover");
  printf("PASS K<=91/20 large=%d nodes=%ld leaves=%ld continuous=%ld depth=%d\n",big,d.count,d.leaves,d.continuous,d.deep);
 }
}
