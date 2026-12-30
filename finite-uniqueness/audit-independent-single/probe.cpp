#include "src/interval.hpp"
int main(){
 envcheck();
 for(int j=-4096;j<=4096;j++){
  double t=j/128.,x=std::ldexp(1.+(j+4096)%31/32.,j/4-1);
  if(!std::isfinite(x)||x==0)continue;
  printf("%.17g %.17g ",t,x);
  for(auto y:{expPoint(t),logPoint(x),root(I(x))})printf("%.17g %.17g ",y.l,y.h);
  puts("");
 }
}
