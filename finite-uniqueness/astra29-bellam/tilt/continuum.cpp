// Uniform distance of the initial score from 0 and the high-root bound.
// All sublevel points are checked, without assuming stationarity.
#include "end.hpp"
static long nodes=0, leaves=0, kept=0, mean_value=0;
static I rangeRatio, rr, aa, cutoff;
static void visit(I r,I A,int depth){
 need(depth<75&&++nodes<=2000000,"sublevel cover");
 I Q=r+A;
 if(Q.l>=(I(98)/100).h){++leaves;return;}
 I d=(1+r)*(expI(A)-1)-A;
 I ratio=d/r;
 if(ratio.l>3.2&&ratio.h<3.98){
   rr=kept?hull(rr,r):r;aa=kept?hull(aa,A):A;
   rangeRatio=kept?hull(rangeRatio,ratio):ratio;
   ++kept;++leaves;return;
 }
 if(r.h<Q.l&&Q.h<1.3){
   using namespace endbox;
   Point c{r.mid(),A.mid(),cutoff};
   I center=residual(c)[2];
   std::array<J,M> z{};
   z[0]=r;z[0].g[0]=1;z[1]=A;z[1].g[1]=1;z[2]=cutoff;
   J t=residual(z)[2];
   ++mean_value;
   if(t.v.l>0||(center+t.g[0]*(r-c[0])+t.g[1]*(A-c[1])).l>0){
     ++leaves;return;
   }
 }
 ++depth;
 if(2*r.wid()>A.wid()){
  double u=r.mid();need(r.l<u&&u<r.h,"r split");
  visit({r.l,u},A,depth);visit({u,r.h},A,depth);
 }else{
  double u=A.mid();need(A.l<u&&u<A.h,"A split");
  visit(r,{A.l,u},depth);visit(r,{u,A.h},depth);
 }
}
int main(){
 envcheck();
 I eps=I(1)/50000;
 cutoff=I(40381)/10000;
 I K(I(4037878).l,I(4037879).h);K=K/1000000;
 I kb=(1+K)*(1+ball(eps.h))-1;
 need(((1+kb)/(1-eps)-1).h<cutoff.l,"unperturbed sublevel");
 visit({.0049,1},{.19,1},0);
 need(2*leaves==nodes+1&&kept>0,"leaves");
 I n=kb-(1+ball(eps.h))*rangeRatio;
 need(n.l>.05&&n.h<.9,"initial score");
 std::printf("PASS tilted continuum Kc<=4.0381 nodes=%ld leaves=%ld kept=%ld Taylor=%ld ",nodes,leaves,kept,mean_value);
 rr.print("r=");aa.print("A=");rangeRatio.print("d/r=");n.print("n(s)=");puts("");
}

