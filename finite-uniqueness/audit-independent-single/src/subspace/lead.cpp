#include "interval.hpp"
namespace lines {
long long nodes=0,cuts=0;
int depth=0;
I T_func;
bool bound(I z,I k,I s,I T,int d=0) {
 ++nodes;
 // z=t=1-v in [0,1-exp(-W-.074)], k=delta
 I A=I(0,1)/16;
 for(int j=15;j>=2;--j)A=I(1)/j+k*A;
 if(k.l>.1)A=excessPoint(k.l)/sq(I(k.l));
 // ONLY the lower endpoint of A is used
 I q=inv(1-k*z);
 // w/z <= min(-log(1-z)/z,W/z)
 I h=I(0,(1+z/(2*(1-z))).h);
 if(z.l>0)h.high((T/z).h);
 if(z.l>0.0001)h.high((ell(z.h)/z.h).h);
 I B=(1-z)*(2-k*z)*sq(q);
 I left=(1-s)*I(A.l);
 I f=1-T_func*h;
 if(f.l>=0 && (left-z*B).l>=0) {depth=std::max(depth,d);return true;}
 if((k*left+z*(f-k*B)).l>=0) {depth=std::max(depth,d);return true;}
 if(d>=54||nodes>3000000) {
  std::printf("FAIL depth %d ",d);z.print("t");k.print("delta");T.print("W");std::puts("");
  return false;
 }
 ++cuts;
 if(z.wid()>=k.wid()){
  double v=z.mid();
  return bound({z.l,v},k,s,T,d+1)&&bound({v,z.h},k,s,T,d+1);
 }
 double v=k.mid();
 return bound(z,{k.l,v},s,T,d+1)&&bound(z,{v,k.h},s,T,d+1);
}
}
int main(){
 using namespace lines;
 envcheck();
 int rows[][3]={{40,48,50},{63,28,50},{83,10,50},{110,4,25}};
 for(auto &p:rows) {
    I W=I(p[0])/100;
    T_func=I(p[2])/100;
    I z=1-expI(-W-range(.074));
    if(!bound({0,z.h},{0,range(.95).h},I(p[1])/100,W))return 1;
 }
 std::printf("PASS prefix derivatives bands 4 nodes %lld cuts %lld depth %d\n",nodes,cuts,depth);
}
