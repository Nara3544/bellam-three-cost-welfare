// Domain bounds and a ball in each of the small charts. Optionally export the
// dyadic data defining all small-chart inequalities for higher-precision use.
#include "local.hpp"
using namespace cert;
void dump(I x){std::printf(" %a %a",x.l,x.h);}
int main(int argc,char**){
 for(int m=7;m<200;++m){
    const auto t=m<12?Target(m,.001,.0035,.023,.006):Target(m,.0005,.002,.03,.01);
    const I rho=I(1)/4096/(m+1)/(m+1);
    const auto ball=[&](I x){return I(x.mid())+pm(rho.h);};
    I r=ball(t.r),Q=r,last=0;
    require(r.subset(t.r),"radius");
    require(t.r.l>=1./32 && t.Q.h<=.75 && (t.Q-t.r).subset({.25,.6875}),"chart ends");
    require(t.K.subset({0,5}),"k");
    for(auto x:t.a){
       auto a=ball(x);
       require(a.subset(x) && x.l>0 && x.h<=.25 && a.l>last.h,"ball inside");
       Q+=a;last=a;
    }
    require(Q.subset(t.Q),"Q ball");
    if(argc>1){
      std::printf("%d",m);
      dump(t.r);dump(t.Q);dump(t.K);
      for(auto a:t.a)dump(a);
      puts("");
    }
 }
 if(argc==1)puts("PASS domain and dyadic interior points for m=7..199, ball radius 1/(4096*(m+1)^2)");
}
