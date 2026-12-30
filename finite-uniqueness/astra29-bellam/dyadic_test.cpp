// Run in the patched directory produced by dyadic.py.
#include "interval.hpp"
#include <iostream>
#include <cinttypes>
int main(){
 envcheck();
 U64 a,b,c,d;
 while(std::scanf("%" SCNx64 " %" SCNx64 " %" SCNx64 " %" SCNx64,&a,&b,&c,&d)==4){
  double x=std::bit_cast<double>(a),y=std::bit_cast<double>(b);
  double z=std::bit_cast<double>(c),w=std::bit_cast<double>(d);
  std::printf("%d %d",dy::sum(x,y,z),dy::product(x,y,z));
  if(std::max({std::abs(x),std::abs(y),std::abs(z),std::abs(w)})<1.e140){
   I u(min(x,y),max(x,y)),v(min(z,w),max(z,w));
   for(I q:{u+v,u-v,u*v,sq(u)})std::printf(" %a %a",q.l,q.h);
  }
  puts("");
 }
}
