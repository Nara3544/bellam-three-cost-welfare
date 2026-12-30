#include "outer.hpp"
using namespace cert;
int main(){
  constexpr int m=200;I K=witness(m).h;Caps R;long n=0;
  std::vector<Box> v={{{.022,.25},{.4,.89}}};
  while(!v.empty()){
    Box B=v.back();v.pop_back();++n;
    auto [r,Q]=B;auto split=[&](){auto [u,b]=divide(B,2.);v.push_back(u);v.push_back(b);};
    if(cut(r,{.0497,.0961}).empty() || cut(Q,{.576,.7106}).empty())continue;
    if((Q-r).l<.20){split();continue;}
    Domain D(r,Q,K,0);if(!cap(D))continue;
    if((D.d0-K*r).l>0)continue;
    if(Q.width()>.004){split();continue;}
    if(D.r.l<.042||!D.Q.subset({.5,.75})||D.beta.l<1.03||D.J.l<1.13){if(Q.width()>.00001){split();continue;}return 41;}
    I Bmax=tightened_B(D);
    if(Q.width()>.00025){
      Caps tmp;
      if(!restrict_large(D,m,Bmax,tmp))continue;
      split();continue;
    }
    restrict_large(D,m,Bmax,R);
  }
  R.print();
  require(R.n>0&&R.box.r.subset({.0605,.0777})&&R.box.Q.subset({.6122,.6618}),"endpoints");
  require(R.B.h<=.00256&&R.am.h<=.01124&&R.k.subset({4.0378,4.05576}),"shape limits");
  require(R.band.subset({.06714,.07252}),"affine restriction");
  printf("PASS m>=%d boxes=%ld\n",m,n);
}
