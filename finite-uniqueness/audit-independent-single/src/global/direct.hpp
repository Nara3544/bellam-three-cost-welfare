#pragma once
#include "interval.hpp"
// Direct interval differentiation of the complete recursion, for 2 <= m <= 6.
// Coordinate order is r, a_1 ... a_m, K. No slope or curvature estimate is used here.
namespace direct {
constexpr int N=8;
using V=std::array<I,N>;
using Mat=std::array<V,N>;
struct Jet{
 I f;V d{};Mat H{};
 Jet()=default;
 Jet(I v):f(v){}
 Jet(double v):f(v){}
};
inline Jet operator+(const Jet& x,const Jet& y){
 Jet z(x.f+y.f);
 for(int i=0;i<N;i++){
  z.d[i]=x.d[i]+y.d[i];
  for(int j=0;j<N;j++)z.H[i][j]=x.H[i][j]+y.H[i][j];
 }
 return z;
}
inline Jet operator-(const Jet& x,const Jet& y){
 Jet z(x.f-y.f);
 for(int i=0;i<N;i++){
  z.d[i]=x.d[i]-y.d[i];
  for(int j=0;j<N;j++)z.H[i][j]=x.H[i][j]-y.H[i][j];
 }
 return z;
}
inline Jet operator*(const Jet& x,const Jet& y){
 Jet z(x.f*y.f);
 for(int i=0;i<N;i++){
  z.d[i]=x.d[i]*y.f+x.f*y.d[i];
  for(int j=0;j<N;j++)z.H[i][j]=x.H[i][j]*y.f+x.f*y.H[i][j]+x.d[i]*y.d[j]+y.d[i]*x.d[j];
 }
 return z;
}
inline Jet operator/(const Jet& x,const Jet& y){
 Jet z(x.f/y.f);
 for(int i=0;i<N;i++)z.d[i]=(x.d[i]-z.f*y.d[i])/y.f;
 for(int i=0;i<N;i++)for(int j=0;j<N;j++)
  z.H[i][j]=(x.H[i][j]-z.f*y.H[i][j]-z.d[i]*y.d[j]-y.d[i]*z.d[j])/y.f;
 return z;
}
struct Tree{
 int m;std::array<Jet,N> z,q;
 Jet d;
 Tree(int count,V B):m(count){
  need(2<=m&&m<=6,"direct count");
  for(int j=0;j<=m+1;j++){z[j]=B[j];z[j].d[j]=1;}
  Jet P=1;
  q[0]=z[0];
  for(int i=1;i<=m;i++){q[i]=q[i-1]+z[i];P=P*(1-z[i]);}
  d=(1+z[0])/P-1-q[m];
 }
 Jet row(int i,const Jet& t)const{
  if(!i)return 0-d;
  Jet y=z[i]*(1-t);
  return row(i-1,t+y)+z[i]*t*(z[m+1]+row(i-1,y)/(q[i-1]+y));
 }
 Jet total()const{return 1+q[m]-row(m,1);}
};
inline void narrow(int m,V& z){
 int k=m+1;
 V c{},delta{},F{};
 for(int i=0;i<=k;i++){c[i]=z[i].mid();delta[i]=z[i]-c[i];}
 Jet Z=Tree(m,z).total(),C=Tree(m,c).total();
 Mat J=Z.H;
 J[k]=Z.d;
 for(int i=0;i<k;i++)F[i]=C.d[i];
 F[k]=C.f;
 // Any finite point matrix is valid in this fixed point inclusion.
 double Y[N][N]{},D[N][N]{};
 for(int i=0;i<=k;i++){
  Y[i][i]=1;
  for(int j=0;j<=k;j++)D[i][j]=J[i][j].mid();
 }
 for(int i=0;i<=k;i++){
  double p=D[i][i];need(std::abs(p)>1.e-9,"preconditioner");
  for(int j=0;j<=k;j++){D[i][j]/=p;Y[i][j]/=p;}
  for(int l=0;l<=k;l++)if(l!=i){
   double x=D[l][i];
   for(int j=0;j<=k;j++){D[l][j]-=x*D[i][j];Y[l][j]-=x*Y[i][j];}
  }
 }
 for(int i=0;i<=k;i++){
  I x=c[i];
  for(int j=0;j<=k;j++){
   x=x-Y[i][j]*F[j];
   I p=(i==j);
   for(int l=0;l<=k;l++)p=p-Y[i][l]*J[l][j];
   x=x+p*delta[j];
  }
  need(z[i].cut(x),"direct stationary hull");
 }
}
inline double pd(int m,const V& z,double factor=0){
 int k=m+1;
 Jet Z=Tree(m,z).total();
 Mat J=Z.H;
 // -T_K' = G. Optionally subtract a multiple of G*(dr^2+dQ^2+sum da^2).
 for(int i=0;i<k;i++)for(int j=0;j<k;j++)J[i][j]=J[i][j]+factor*(1+(i==j))*Z.d[k];
 double lo=1.e9;
 for(int l=0;l<k;l++){
  if(J[l][l].l<=0)return -1;
  lo=min(lo,J[l][l].l);
  for(int i=l+1;i<k;i++)for(int j=l+1;j<k;j++)
   J[i][j]=J[i][j]-J[i][l]*J[l][j]/J[l][l];
 }
 return lo;
}
}
