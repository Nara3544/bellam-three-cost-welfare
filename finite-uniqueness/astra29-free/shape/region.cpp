// Apply (38) and repeat the necessary endpoint tests with a 500-rank trial.
#include "outer.hpp"
using namespace cert;
int main(){
 constexpr int m=500;
 I K=witness(m).h;
 Caps R;long n=0;
 std::vector<Box> todo={{{.0605,.0777},{.6122,.6618}}};
 while(!todo.empty()){
    Box B=todo.back();todo.pop_back();++n;
    auto [r,Q]=B;
    auto split=[&](){auto [u,b]=divide(B,2.);todo.push_back(u);todo.push_back(b);};
    if(cut(r-.25*(Q-.64),{.06714,.07252}).empty())continue;
    Domain D(r,Q,K,0);
    if(!cap(D))continue;
    if(Q.width()>.0025){split();continue;}
    require(D.Q.subset({.50,.75})&&D.r.l>=.042&&D.J.l>=1.13&&D.beta.l>=1.03,"metric");
    I Bmax=I(0,min(.00256,tightened_B(D).h));
    if(Q.width()>.00003){
      Caps tmp;
      if(!restrict_large(D,m,Bmax,tmp))continue;
      split();continue;
    }
    restrict_large(D,m,Bmax,R);
 }
 R.print();
 require(R.n>0&&R.box.r.subset({.0647,.0715})&&R.box.Q.subset({.6283,.6484}),"endpoints");
 require(R.B.h<=.001021&&R.am.h<=.00437&&R.k.subset({4.0378,4.0451}),"shape");
 require(R.band.subset({.06762,.06945}),"band");
 printf("PASS m>=500, endpoint nodes=%ld\n",n);
}
