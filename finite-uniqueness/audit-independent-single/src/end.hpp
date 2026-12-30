#pragma once
#include "gates.hpp"
namespace endbox{
using ::expI;
using ::logI;
using ::hc;
constexpr int M=12;
using Point=std::array<I,M>;
struct J{
 I v;
 Point g{};
 J()=default; J(I a):v(a){} J(double a):v(a){}
};
inline J operator+(const J&a,const J&b){J c(a.v+b.v);for(int i=0;i<M;i++)c.g[i]=a.g[i]+b.g[i];return c;}
inline J operator-(const J&a,const J&b){J c(a.v-b.v);for(int i=0;i<M;i++)c.g[i]=a.g[i]-b.g[i];return c;}
inline J operator*(const J&a,const J&b){J c(a.v*b.v);for(int i=0;i<M;i++)c.g[i]=a.g[i]*b.v+b.g[i]*a.v;return c;}
inline J operator/(const J&a,const J&b){J c(a.v/b.v);for(int i=0;i<M;i++)c.g[i]=(a.g[i]-c.v*b.g[i])/b.v;return c;}
inline J expI(const J&a){J y(::expI(a.v));for(int i=0;i<M;i++)y.g[i]=a.g[i]*y.v;return y;}
inline J logI(const J&a){J y(::logI(a.v));for(int i=0;i<M;i++)y.g[i]=a.g[i]/a.v;return y;}
inline J hc(const J&a,const J&b){
 J y(::hc(a.v,b.v));
 I s=::expI(a.v-b.v);
 I f=y.v+1-(1+b.v)/a.v,d=(y.v+1-s)/(1+b.v)+s/b.v;
 for(int i=0;i<M;i++)y.g[i]=f*a.g[i]+d*b.g[i];return y;
}
template<class T>
std::array<T,3> residual(const std::array<T,M>&z){
 auto [r,A,K,u,v,x,ec,gc,rc,Db,w2,w3]=z;
 T Q=r+A,q=r+u,b=Q-v,H=hc(r,Q),h=1+H+ec,C=(1+r)*expI(A+x);
 T d=C-1-Q;
 T G=(r-1)*H+(1+Q)*logI(1+A/r)-A-gc;
 T e=(Q-q*(h-u/r-w2))/(1-u);
 T Ra=K*(b-1)+(d+K*(1-r))*expI(v-A)+rc;
 return {h*expI(A+x)*q/(1-u)+d*q/(r*r)+d/q*(e+w3)-K*(1+e),
  h*(C/(1-v)-1)+(Ra/b-Db+v*K)/(1+Q)-K,
  1+Q+h*d-K*G};
}
inline bool contract(Point& z){
 if((z[0]+z[1]-z[4]).l<=0)return true;
 Point center,shift;
 std::array<J,M> box{};
 for(int i=0;i<M;i++){
  center[i]=z[i].mid();shift[i]=z[i]-center[i];
  box[i]=z[i];box[i].g[i]=1;
 }
 auto F=residual(center);
 auto D=residual(box);
 double m[3][6]{};
 for(int i=0;i<3;i++)for(int j=0;j<3;j++){m[i][j]=D[i].g[j].mid();m[i][j+3]=(i==j);}
 for(int i=0;i<3;i++){
  double d=m[i][i];if(std::abs(d)<1e-8)return true;
  for(double &x:m[i])x/=d;
  for(int j=0;j<3;j++)if(i!=j){
   double f=m[j][i];for(int k=0;k<6;k++)m[j][k]-=f*m[i][k];
  }
 }
 for(int i=0;i<3;i++){
  I f=0;Point a{};
  for(int j=0;j<3;j++){
   f=f+m[i][j+3]*F[j];
   for(int k=0;k<M;k++)a[k]=a[k]+m[i][j+3]*D[j].g[k];
  }
  Point tail{};I h=0;
  for(int j=M-1;j>=0;j--){tail[j]=h;h=h+a[j]*shift[j];}
  if(!(h+f).has(0))return false;
  for(int j=0;j<M;j++){
   I sum=f+tail[j];
   if(a[j].l>0){if(!shift[j].cut(-sum/a[j]))return false;}
   if(a[j].h<0){if(!shift[j].cut(sum/(-a[j])))return false;}
   f=f+a[j]*shift[j];
  }
 }
 for(int i=0;i<M;i++)if(!z[i].cut(center[i]+shift[i]))return false;
 return true;
}
}
