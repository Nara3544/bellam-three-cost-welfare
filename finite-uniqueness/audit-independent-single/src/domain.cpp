#include "witness.hpp"
struct Domain {
 int n;I K;
 long count=0;int deep=0;
 bool clear(I r,I A,bool big){
  I Q=r+A;
  if(!big&&r.l>=.0151&&r.h<=.3299&&A.l>=.3301&&A.h<=.9699)return true;
  double cut=.3199;
  if(big&&A.h<cut)return true;
  I m2=0,x=0,hr=0;
  if(n){
   m2=sq(A)/n;x=n*excess(A/n);
  }
  if(big){
   I rest=pospart(A-cut);
   I rest2=n?sq(rest)/(n-1):I(0);
   m2=I(max(m2.l,(sq(I(cut))+rest2).l));
   x=I(max(x.l,(excessPoint(cut)+(n?(n-1)*excess(nonneg(rest/(n-1))):I(0))).l));
  }
  I C=(1+r)*expI(A+x),d=(1+I(r.l))*(expI(I(A.l)+x)-1)-A.l;
  if((d-K*r).l>0)return true;
  I L=logI(1+A/r);
  hr=L+m2.l/(2*sq(Q));
  if(big&&Q.l>cut){
   I z=I(cut)/(Q-cut);
   hr.low((L+z-logI(1+z)+(m2.l-sq(I(cut)))/(2*sq(Q))).l);
  }
  I D=(sq(A)-m2.l)/4;
  I J=(sq(A)/4-r*A*.5+sq(r)*L*.5);
  if(n)J=J*(n-2)/(n-1);
  double add=min(D.h,J.h);
  return (C+d*(hr+add/Q)-K*(A+add)).l>0;
 }
 bool rec(I r,I A,bool big,int k){
  ++count;deep=max(deep,k);
  if(clear(r,A,big))return true;
  if(k>=45){r.print("r");A.print("A");puts("unresolved");return false;}
  if(3*r.wid()>A.wid())return rec(I(r.l,r.mid()),A,big,k+1)&&rec(I(r.mid(),r.h),A,big,k+1);
  return rec(r,I(A.l,A.mid()),big,k+1)&&rec(r,I(A.mid(),A.h),big,k+1);
 }
};
int main(){
 envcheck();
 I cap13=witness(12,I(436)/100); need(cap13.h<0,"k=13 cap");show(cap13,"T at k=13, K=4.36 ");
 for(int m:{7,8,9}){
  I K=I(m==7?454362:m==8?448146:443300)/100000;
  I res=short_trial(m,K);need(res.h<0,"trial");res.print("T");puts("");
  for(bool big:{false,true}){
   Domain d{m==9?0:m,K};
   bool ok=d.rec(I(.002,12),I(.15,1.75),big,0);
   need(ok,"initial enclosure");
   printf("m%s%d large=%d %s %ld nodes depth %d\n",m==9?">=":"=",m,int(big),ok?"PASS":"FAIL",d.count,d.deep);
  }
 }
}
