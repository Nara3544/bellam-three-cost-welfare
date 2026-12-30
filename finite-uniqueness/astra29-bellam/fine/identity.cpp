#include "compare.hpp"
#include "end.hpp"
// Outputs for the independent numerical Taylor propagation in identity.py.
// No values from here are used to delimit the proof boxes.
using namespace fine;
int main(){
 envcheck();
 int i,j,k,n;
 while(scanf("%d %d %d %d",&i,&j,&k,&n)==4){
   I r=I(i)/256,L=I(j)/256,q=I(k)/256,K=I(n)/100;
   auto z=Datum(r,L,K);
   auto pair0=pair(z,q);
   I t=logI((r+L)/q)/logI((r+L)/r);
   for(int mode:{0,1,2}){
     bool major=mode==1;
     I b=mode==2?I(114)/125:I(0);
     auto a=major?pair0[1]:pair0[0]-b*pair0[1];
     auto p=Params(A(r,0),A(L,1),K,b);
     I g,h;
     need(p.bound(t,g,h,major),"test positive coefficient");
     auto x=end(A(r,0),A(L,1),K,b,major);
     for(I value:{a.h,a.hp,h,2*g*h/q,x.rr.range(),x.rq.range(),x.qq.range()})value.print();
     puts("");
   }
 }
}
