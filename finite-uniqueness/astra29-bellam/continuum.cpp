// Exclude continuous stationary odds K>=203/50 on (G3).
// The lower sublevel is the independent limit.cpp certificate.
#include "end.hpp"
long nodes=0,leaves=0;
int depth=0;
bool exclude(I r,I A){
 I Q=r+A,H=hc(r,Q),d=(1+r)*expI(A)-1-Q;
 I G=(r-1)*H+(1+Q)*logI(1+A/r)-A;
 if(!G.cut(A+I(0,.25)*sq(A)))return true;
 I K=(1+Q+d*(1+H))/G;
 if(!K.low((I(203)/50).l)||!K.high(7.5))return true;
 endbox::Point z{r,A,K};
 for(int i=0;i<3;i++){
  for(I v:endbox::residual(z))if(!v.has(0))return true;
  if(!endbox::contract(z))return true;
 }
 return false;
}
void cover(I r,I A,int d=0){
 need(++nodes<1000000&&d<55,"continuous stationarity cover");
 depth=max(depth,d);
 if(exclude(r,A)){++leaves;return;}
 if(3*r.wid()>A.wid()){
  double m=r.mid();cover(I(r.l,m),A,d+1);cover(I(m,r.h),A,d+1);
 }else{
  double m=A.mid();cover(r,I(A.l,m),d+1);cover(r,I(m,A.h),d+1);
 }
}
int main(){
 envcheck();
 cover(I(.0149,.401),I(.269,.901));
 need(2*leaves==nodes+1,"subdivision tree");
 printf("PASS continuum exclusion K>=203/50 on (G3) nodes=%ld leaves=%ld depth=%d\n",
        nodes,leaves,depth);
}
