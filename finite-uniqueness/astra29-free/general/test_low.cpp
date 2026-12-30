#include "low.hpp"
using namespace low;
int main(){
   double b,v,r,c,M,t;
   int N;
   while(std::scanf("%lf %lf %lf %lf %lf %lf %d",&b,&v,&r,&c,&M,&t,&N)==7){
      Dual d{v,b,r,c};
      double price=d.choose(M);
      Growth g(t,N);
      std::printf("%a %a %a %a %a %a %a\n",
                  price,d.peak().h,d.excess(0).h,d.excess(price).h,
                  (price*I(M)+d.excess(price)).h,g.gap.l,g.gap.h);
   }
}
