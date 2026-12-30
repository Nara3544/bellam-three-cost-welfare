// Produce stress data for the independent Python big-integer check.
#include "fixed.hpp"
#include "polynomial.hpp"
#include <random>
using Z=Dyad::Int;
void integer(Z x){
 char tmp[64];int n=0;bool neg=x<0;if(neg)x=-x;
 do{tmp[n++]='0'+int(x%10);x/=10;}while(x>0);
 if(neg)putchar('-');
 while(n)putchar(tmp[--n]);
 putchar(' ');
}
void show(Dyad x){integer(x.l);integer(x.h);}
int main(){
 envcheck();std::mt19937_64 g(928406);
 auto any=[&](int bits){
  Z x=Z(g()>>1)*(Z(1)<<48)+(g()>>16);
  return (x>>(111-bits))*(g()%2?1:-1);
 };
 for(int i=0;i<10000;i++){
  Z a=any(108),b=any(108);
  printf("floor ");integer(a);integer(b);integer(Dyad::lower(a,b));putchar('\n');
  a=any(101);b=any(101);
  Dyad u(min(a,b),max(a,b));
  a=any(101);b=any(101);
  Dyad v(min(a,b),max(a,b));
  printf("mul ");show(u);show(v);show(u*v);putchar('\n');
  Z c=Dyad::mag(any(101))+Dyad::unit/64;
  printf("rec ");integer(c);show(Dyad::inverse(c));putchar('\n');
 }
 for(int m:{3,5,7,8,9}){
  for(int d:{4,12,96}){
   Polys<Dyad> p(m,d);
   p.z[0]=Dyad::exact(3./32);
   for(int j=1;j<=m;j++)p.z[j]=Dyad::exact((10+j)/256.);
   Dyad k=Dyad::exact(4.25);
   p.prepare();p.forward(k);p.backward(k);
   printf("jet %d %d ",m,d);show(p.T);show(p.G);
   for(auto t:p.grad)show(t);
   putchar('\n');
  }
 }
}
