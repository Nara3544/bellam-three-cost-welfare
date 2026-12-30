#include "low.hpp"
using namespace low;
int main(){
  I bound=I(735)/100;
  for(Regime p:regimes){
    double top=0;
    int cnt=0;
    for(int i=14745;i<112722;i++){
      I t=I(i,i+1)/65536;
      Growth g(t,p.N);
      I s=1-g.C/((1+p.cap)*g.A);
      if(s.h<=0)continue;
      I den=g.gap+g.A*s.h;
      require(den.l>0,"denominator");
      I ub=p.cap*s.h/den;
      top=max(top,ub.h);
      ++cnt;
    }
    std::printf("N %d ratio < %.12g, %d cells retained\n",p.N,up(top),cnt);
    require(top<bound.l,"ratio bound");
  }
  double worst=0,at=0;
  int ct=0;
  for(int i=2048;i<15053;i++){
     I z=I(i,i+1)/2048;
     I M=pos((1-z/bound)*I(4544)/1000);
     Dual d{z.h,z.h,0};
     double lamp=d.choose(M.h);
     double ub=min((d.peak()*M).h,(lamp*M+d.excess(lamp)).h);
     if(ub>worst){worst=ub;at=z.l;}
     ++ct;
  }
  std::printf("Maximum upper endpoint %.14g at left %.12g, %d cells\n",worst,at,ct);
  require(worst<1,"low closure");
  puts("PASS low closure");
}

