// Verification for the direct buyer proof on the same tubes as finite.cpp.
// The infinite range is handled by closed inequalities in BUYER.md.
#include "local.hpp"
using namespace cert;
int main(){
 double slope=10, tail=0;
 int sl=0,ta=0;
 for(int m=7;m<=199;m++){
   auto t=m<12?Target(m,.001,.0035,.023,.006):Target(m,.0005,.002,.03,.01);
   auto u=t.tube();
   I prod=1, plus=0, loss=0;
   for(const auto &c:u.t){
      prod*=1-c.a;
      I n=u.k-u.d/c.q;
      require(n.l>0,"positive initial lower bound");
      plus+=c.a*(inv(prod)-1)*n;
   }
   I back=1;
   for(int i=m-1;i>=0;--i){
      const auto &c=u.t[i];
      loss+=sq(c.a)*back*c.R/sq(c.q);
      back*=1-c.a;
   }
   I a=u.r+prod*plus-loss;
   I b=(1-prod)*(u.k-u.d/u.r);
   require(a.l>0&&b.h<1,"buyer check");
   if(a.l<slope)slope=a.l,sl=m;
   if(b.h>tail)tail=b.h,ta=m;
 }
 printf("PASS m=7..199, smallest lower bound for U_m'(1)-1 %.11g (m=%d), largest upper bound for sigma*(1-P_m) %.11g (m=%d)\n",slope,sl,tail,ta);
 I r(.0605,.0777),Q(.6122,.6618),k(4.0378,4.05576),B(0,.00256),am(0,.01124);
 I A=Q-r, xi=am/r; 
 // Evaluate the same lower bound with each of its increasing arguments at the lower end.
 I a=A.l,dmin=r.l*a+(1+I(r.l))*sq(a)*(.5+a/6);
 I loss=(k*r.h)*(1+xi)*B/(r*Q)+.5*k*B;
 I prod=expi(-A-B*(.5+am/(3*(1-am))));
 I more=(1-prod)*(k-dmin/r);
 require((sq(r)-B).l>0&&loss.h<r.l&&more.h<1,"large buyer check");
 printf("PASS m>=200, lower bound for U_m'(1)-1 %.11g, upper bound for sigma*(1-P_m) %.11g\n",(r-loss).l,more.h);
}
