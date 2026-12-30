#include "arithmetic.hpp"
using namespace cert;
int main(){
  std::vector<std::pair<I,I>> v={{{.001,4.},{1,4.}}};
  I M(2,0),a(2,0);long n=0;
  while(v.size()){
    auto [r,A]=v.back();v.pop_back();n++;
    I e=1;
    for(int j=9;j>=1;j--)e=1+A*e/j;
    I d=(1+r)*e-1-r-A;
    I u=logi(1+A/r);
    I G=A+.5*(.5*sq(A)-r*A+sq(r)*u);
    if((1+r+A+d*(1+u)-I(91)*G/20).l>0)continue;
    I L=A-r*u;
    if(L.h<1){
       M=hull(M,L);a=hull(a,A);continue;
    }
    if(max(r.width(),A.width())<1e-6){show(r);show(A);show(L);puts("");return 1;}
    if(r.width()>A.width()){
       v.push_back({I(r.l,r.mid()),A});v.push_back({I(r.mid(),r.h),A});
    }else{
       v.push_back({r,I(A.l,A.mid())});v.push_back({r,I(A.mid(),A.h)});
    }
  }
  printf("PASS activation n=%ld M bound %.12g\n",n,M.h);
}
