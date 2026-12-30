#pragma once
#include "finite.hpp"
#include <numeric>
using DVec=std::vector<double>;
using Dense=std::vector<DVec>;
// A floating Cholesky factor is only a proposal. project() / check() verify all signs.
inline bool cholesky(Dense &l){
 int n=l.size();
 for(int i=0;i<n;i++)for(int j=0;j<=i;j++){
  double x=l[i][j];for(int k=0;k<j;k++)x-=l[i][k]*l[j][k];
  if(i==j){if(!(x>0))return false;l[i][i]=std::sqrt(x);}
  else l[i][j]=x/l[j][j];
 }
 return true;
}
inline DVec propose(const Mat&m){
 int n=m.size()-1;
 Dense l(n,DVec(n));
 for(int i=0;i<n;i++)for(int j=0;j<=i;j++){
  int x=i==0?0:i+1,y=j==0?0:j+1;
  l[i][j]=(m[x][y]+m[1][y]+m[x][1]+m[1][1]).mid();
 }
 DVec w(n+1,1.);
 if(!cholesky(l))return w;
 for(int j=0;j<=n;j++){
  DVec v(n);double a=0;
  for(int i=0;i<n;i++){
   double u=(j==1||j==(i==0?0:i+1))?1.:0.;
   for(int k=0;k<i;k++)u-=v[k]*l[i][k];
   v[i]=u/l[i][i];a+=v[i]*v[i];
  }
  w[j]=std::sqrt(a);
 }
 return w;
}
struct MatrixTest{
 const Mat&m;
 int n;
 Mat mid,rad;
 DVec w;
 mutable double maxerr=0;
 MatrixTest(const Mat&x):m(x),n(x.size()),mid(n,Vec(n)),rad(n,Vec(n)),w(propose(x)){
  for(int i=0;i<n;i++)for(int j=0;j<n;j++){
   mid[i][j]=m[i][j].mid();rad[i][j]=(m[i][j]-mid[i][j]).mag();
   need(m[i][j].l==m[j][i].l&&m[i][j].h==m[j][i].h,"symmetry");
  }
 }
 Mat lower(double factor)const{
  Mat h=mid;
  for(int i=0;i<n;i++){
   need(w[i]>0&&std::isfinite(w[i]),"weights");
   I d=0;
   for(int j=0;j<n;j++)d=d+rad[i][j]*w[j];
   h[i][i]=(h[i][i]-factor*d/w[i]).l;
  }
  return h;
 }
 bool check(const Mat&b)const{
  constexpr double delta=1.e-6;
  Dense l(n-1,DVec(n-1));Mat c(n-1,Vec(n-1));
  for(int i=0;i<n-1;i++)for(int j=0;j<=i;j++){
   int x=i==0?0:i+1,y=j==0?0:j+1;
   c[i][j]=b[x][y]+b[1][y]+b[x][1]+b[1][1];
   l[i][j]=c[i][j].mid()-(i==j?delta:0.);
  }
  if(!cholesky(l))return false;
  Vec err(n-1);
  for(int i=0;i<n-1;i++)for(int j=0;j<=i;j++){
   I f=c[i][j]-(i==j?delta:0.);
   for(int k=0;k<=j;k++)f=f-I(l[i][k])*l[j][k];
   err[i]=err[i]+f.mag();if(i!=j)err[j]=err[j]+f.mag();
  }
  maxerr=0;for(I v:err)maxerr=max(maxerr,v.h);
  if(!(maxerr<delta/10))return false;
  return true;
 }
 bool prove(double factor=1.) const{
  need(factor>=1,"factor");
  return check(lower(factor));
 }
};
