#pragma once
#include "real.hpp"
#include <memory>
namespace dif {
inline int cells=0,count=0,depth=0;
inline Vec steps;
inline Vec axis;
constexpr int TOP=60;
inline unsigned long choose[TOP+1][TOP+1]{};
inline I mul(const I&a,unsigned long m){
 I r;mpfr_mul_ui(r.l.x,a.l.x,m,down);mpfr_mul_ui(r.h.x,a.h.x,m,up);return r;
}
inline void geometry(I r,I Q,int n,int j){
 static_assert(sizeof(unsigned long)>=8);
 req(n>=8&&n<4096&&j>=4&&j<=TOP,"grid dimensions");
 cells=n;count=2*n+1;depth=j;
 steps.resize(n);
 axis.resize(count);
 I h=log(Q/r)/n;
 axis[0]=r;axis[n]=Q;
 for(int i=1;i<n;i++)axis[i]=r*exp(i*h);
 for(int i=0;i<n;i++){steps[i]=axis[i+1]-axis[i];req(steps[i].l.sign()>0,"ordered grid");}
 for(int i=0;i<n;i++)axis[n+1+i]=hull(axis[i],axis[i+1]);
 for(int i=0;i<=TOP;i++){
  choose[i][0]=choose[i][i]=1;
  for(int k=1;k<i;k++)choose[i][k]=choose[i-1][k-1]+choose[i-1][k];
 }
}
// Taylor coefficients f^[j]=f^(j)/j! at nodes 0..n and over entire
// cells n+1..2n. A null pointer is an identically constant function.
struct Path {
 using Data=std::vector<Vec>;
 int j=TOP;
 std::shared_ptr<Data>d;
 I val;
 Path()=default;
 Path(const I&r):val(r){}
 Path(int n):val(n){}
 static Path make(int j){
  req(0<=j&&j<=depth,"curve derivative depth");
  Path z;z.j=j;z.d=std::make_shared<Data>(count,Vec(j+1));return z;
 }
 bool num()const{return !d;}
 bool zero()const{return num()&&val.zero();}
 const I& at(int i,int k)const{
  static const I none=0;
  req(0<=k&&k<=j&&0<=i&&i<count,"curve index");
  return num()?(k?none:val):(*d)[i][k];
 }
 const I& left(int k=0)const{return at(0,k);}
 const I& right(int k=0)const{return at(cells,k);}
 I range(int k=0)const{
  if(num())return at(0,k);
  I r=at(cells+1,k);
  for(int i=cells+2;i<count;i++)r=hull(r,at(i,k));
  return r;
 }
 double maxerr(int k=0)const{
  double v=0;for(int i=0;i<=cells;i++)v=std::max(v,at(i,k).rad2());return v;
 }
 // Decrease the cell enclosures by Taylor's theorem using the left node.
 void tight(){
  if(num())return;
  req(d.use_count()==1,"unique curve for contraction");
  for(int i=0;i<cells;i++){
   I dx=hull(I(0),steps[i]);
   auto &u=(*d)[i],&z=(*d)[cells+1+i];
   for(int k=0;k<j;k++){
    I e=mul(z[j],choose[j][k]);
    for(int a=j-1;a>=k;a--)e=e*dx+mul(u[a],choose[a][k]);
    z[k].cut(e);
   }
  }
 }
 Path trunc(int n)const{
  req(n>=0&&n<=j,"truncating a curve");
  Path a=*this;if(!num())a.j=n;return a;
 }
 Path deriv(int k)const{
  if(!k||zero())return *this;
  if(num())return 0;
  req(k>0&&k<=j,"derivative order");
  Path r=make(j-k);
  for(int i=0;i<count;i++)for(int a=k;a<=j;a++)
    (*r.d)[i][a-k]=mul((*d)[i][a],choose[a][k]);
  return r;
 }
 I integral()const{
  if(num())return val*(axis[cells]-axis[0]);
  I r=0;
  for(int i=0;i<cells;i++){
   I step=steps[i],u=at(cells+1+i,j)/(j+1);
   for(int k=j-1;k>=0;k--)u=u*step+at(i,k)/(k+1);
   r+=u*step;
  }
  return r;
 }
};
using Fields=std::vector<Path>;
inline Path operator+(const Path&x,const Path&y){
 if(x.zero())return y;
 if(y.zero())return x;
 if(x.num()&&y.num())return x.val+y.val;
 Path z=Path::make(std::min(x.j,y.j));
 for(int i=0;i<count;i++)for(int k=0;k<=z.j;k++)(*z.d)[i][k]=x.at(i,k)+y.at(i,k);
 return z;
}
inline Path operator-(const Path&x,const Path&y){
 if(y.zero())return x;
 if(x.num()&&y.num())return x.val-y.val;
 Path z=Path::make(std::min(x.j,y.j));
 for(int i=0;i<count;i++)for(int k=0;k<=z.j;k++)(*z.d)[i][k]=x.at(i,k)-y.at(i,k);
 return z;
}
inline Path operator-(const Path&x){return Path()-x;}
inline Path operator*(const Path&x,const Path&y){
 if(x.zero()||y.zero())return 0;
 if(x.num()&&y.num())return x.val*y.val;
 if(x.num())return y*x;
 Path z=Path::make(std::min(x.j,y.j));
 for(int i=0;i<count;i++){
  auto&p=(*z.d)[i];auto&u=(*x.d)[i];
  if(y.num()){
   for(int k=0;k<=z.j;k++)p[k]=u[k]*y.val;
  }else{
   auto&v=(*y.d)[i];
   for(int k=0;k<=z.j;k++)if(!u[k].zero())
    for(int a=0;a<=z.j-k;a++)if(!v[a].zero())p[k+a]+=u[k]*v[a];
  }
 }
 return z;
}
inline Path operator/(const Path&x,int n){
 if(x.num())return x.val/n;
 Path z=Path::make(x.j);
 for(int i=0;i<count;i++)for(int k=0;k<=x.j;k++)(*z.d)[i][k]=x.at(i,k)/n;
 return z;
}
inline Path inv(const Path&x){
 if(x.num())return inv(x.val);
 Path z=Path::make(x.j);
 for(int i=0;i<count;i++){
  auto&v=(*z.d)[i];auto&u=(*x.d)[i];
  v[0]=inv(u[0]);
  for(int k=1;k<=x.j;k++){
   I t=0;
   for(int j=1;j<=k;j++)t+=u[j]*v[k-j];
   v[k]=-t*v[0];
  }
 }
 return z;
}
inline Path sqrt(const Path&x){
 if(x.num())return sqrt(x.val);
 Path z=Path::make(x.j);
 for(int i=0;i<count;i++){
  auto&v=(*z.d)[i];auto&u=(*x.d)[i];
  if(u[0].l.sign()<=0){printf("negative cell %d ",i);u[0].print();puts("");}
  v[0]=sqrt(u[0]);
  I f=inv(2*v[0]);
  for(int k=1;k<=x.j;k++){
   I t=u[k];
   for(int j=1;j<k;j++)t-=v[j]*v[k-j];
   v[k]=t*f;
  }
 }
 return z;
}
inline Path coordinate(){
 Path v=Path::make(depth);
 for(int i=0;i<count;i++){
  (*v.d)[i][0]=axis[i];(*v.d)[i][1]=1;
 }
 return v;
}
inline Path dot(const Fields&x,const Fields&y){
 req(x.size()==y.size(),"dot size");Path r;
 for(size_t i=0;i<x.size();i++)r=r+x[i]*y[i];
 return r;
}
inline Fields add(const Fields&x,const Fields&y){
 req(x.size()==y.size(),"sum size");Fields r(x.size());
 for(size_t i=0;i<x.size();i++)r[i]=x[i]+y[i];
 return r;
}
inline Fields deriv(const Fields&x,int k){
 Fields y(x.size());
 for(size_t i=0;i<x.size();i++)y[i]=x[i].deriv(k);
 return y;
}
inline Fields scale(const Path&a,const Fields&x){
 Fields r(x.size());for(size_t i=0;i<x.size();i++)r[i]=a*x[i];return r;
}
}
