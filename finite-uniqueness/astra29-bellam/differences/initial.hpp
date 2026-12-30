#pragma once
#include "real.hpp"
namespace dif {
// Unknowns for the four endpoint equations: r,Q,d,K. The last two
// equations use zero step. The same Jacobian will be used at each order.
struct Dual{
 I v;
 std::array<I,4> g{};
 Dual()=default;
 Dual(const I&x):v(x){}
 Dual(int x):v(x){}
 Dual(I x,int i):v(x){g[i]=1;}
};
inline Dual operator+(const Dual&a,const Dual&b){Dual r(a.v+b.v);for(int i=0;i<4;i++)r.g[i]=a.g[i]+b.g[i];return r;}
inline Dual operator-(const Dual&a,const Dual&b){Dual r(a.v-b.v);for(int i=0;i<4;i++)r.g[i]=a.g[i]-b.g[i];return r;}
inline Dual operator*(const Dual&a,const Dual&b){Dual r(a.v*b.v);for(int i=0;i<4;i++)r.g[i]=a.g[i]*b.v+a.v*b.g[i];return r;}
inline Dual operator/(const Dual&a,const Dual&b){Dual r(a.v/b.v);for(int i=0;i<4;i++)r.g[i]=(a.g[i]-r.v*b.g[i])/b.v;return r;}
inline Dual exp(const Dual&a){Dual r(exp(a.v));for(int i=0;i<4;i++)r.g[i]=a.g[i]*r.v;return r;}
inline Dual log(const Dual&a){Dual r(log(a.v));for(int i=0;i<4;i++)r.g[i]=a.g[i]/a.v;return r;}
inline Dual eiMinus(const Dual&a){Dual r(eiMinus(a.v));I f=exp(-a.v)/a.v;for(int i=0;i<4;i++)r.g[i]=a.g[i]*f;return r;}
inline std::pair<Vec,Matrix> base(const Vec&z){
 Dual r(z[0],0),Q(z[1],1),d(z[2],2),K(z[3],3);
 Dual C=(1+r)*exp(Q-r);
 Dual H=exp(r)*(1+Q)*(eiMinus(Q)-eiMinus(r))-1+exp(r-Q),mass=1+H;
 Dual G=(r-1)*H+(1+Q)*log(Q/r)-(Q-r),W=K*G-d*mass;
 Dual U=K*(Q-1)+(d+K*(1-r))*exp(r-Q);
 Dual c=C*mass;
 Dual L0=c-(1+Q-r*mass)*(K-d/r),L1=c-K-(W-U/Q)/(1+Q);
 Dual f[]={C-1-Q-d,1+Q-W,c/(1+r)-L0,1-mass+L1};
 Vec v(4);Matrix m(4,Vec(4));
 for(int j=0;j<4;j++){
  v[j]=f[j].v;
  for(int i=0;i<4;i++)m[j][i]=f[j].g[i];
 }
 return {v,m};
}
inline Vec estimate(){
 // The initial interval is only a proposed search box. The inclusion
 // below proves existence here without using any printed data.
 Vec p(4);
 p[0]=hull(I::dec(".0678725052"),I::dec(".0678725053"));
 I A=hull(I::dec(".5724882349"),I::dec(".5724882351"));
 p[1]=p[0]+A;
 p[3]=hull(I::dec("4.0378781720"),I::dec("4.0378781721"));
 p[2]=(1+p[0])*exp(A)-1-p[1];
 for(int i=0;i<6;i++){
  Vec x=p;for(I&v:x)v=v.mid();
  auto J=base(p).second;auto f=base(x).first;
  if(i==0){
   Matrix H(4,Vec(4));
   for(int j=0;j<4;j++){
    Vec e(4);e[j]=1;auto col=solve(J,e);
    for(int k=0;k<4;k++)H[k][j]=col[k].mid();
   }
   solve(H,Vec(4));
   for(int j=0;j<4;j++){
    I y=x[j];
    for(int k=0;k<4;k++){
     y-=H[j][k]*f[k];
     I d=(j==k?1:0);
     for(int l=0;l<4;l++)d-=H[j][l]*J[l][k];
     y+=d*(p[k]-x[k]);
    }
    req(p[j].l<y.l&&y.h<p[j].h,"strict inclusion for endpoint equations");
   }
   puts("PASS four endpoint equations: strict interior fixed-point enclosure");
  }
  auto delta=solve(J,f);
  for(int j=0;j<4;j++)p[j].cut(x[j]-delta[j]);
 }
 for(const auto&x:p){x.print(" ",23);req(x.rad2()<1.e-38,"initial precision");}
 puts("");
 return p;
}
}
