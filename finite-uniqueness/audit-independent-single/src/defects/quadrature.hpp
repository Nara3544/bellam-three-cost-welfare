// Jets for the continuous comparison and for the two integrals in one cell.
// The three coordinates are (q, width, Q). No moving-mesh identities.
#pragma once
#include "gates.hpp"
namespace defect_ad {
struct J {
 I v, g[3]{}, h[3][3]{};
 J(I x):v(x){}
 J(double x=0):v(x){}
 static J coordinate(I x,int i){J r(x);r.g[i]=1;return r;}
};
inline J operator+(const J&x,const J&y){
 J b(x.v+y.v);
 for(int i=0;i<3;i++){
  b.g[i]=x.g[i]+y.g[i];
  for(int j=0;j<=i;j++)b.h[i][j]=x.h[i][j]+y.h[i][j];
 }
 return b;
}
inline J operator-(const J&x,const J&y){
 J b(x.v-y.v);
 for(int i=0;i<3;i++){
  b.g[i]=x.g[i]-y.g[i];
  for(int j=0;j<=i;j++)b.h[i][j]=x.h[i][j]-y.h[i][j];
 }
 return b;
}
inline J operator*(const J&x,const J&y){
 J b(x.v*y.v);
 for(int i=0;i<3;i++){
  b.g[i]=x.g[i]*y.v+y.g[i]*x.v;
  for(int j=0;j<=i;j++)b.h[i][j]=x.h[i][j]*y.v+y.h[i][j]*x.v+x.g[i]*y.g[j]+x.g[j]*y.g[i];
 }
 return b;
}
inline J unary(const J&x,I f,I df,I ddf){
 J y(f);
 for(int i=0;i<3;i++){
  y.g[i]=df*x.g[i];
  for(int j=0;j<=i;j++)y.h[i][j]=df*x.h[i][j]+ddf*x.g[i]*x.g[j];
 }
 return y;
}
inline J invj(const J&x){I z=inv(x.v);return unary(x,z,-sq(z),2*cube(z));}
inline J operator/(const J&x,const J&y){return x*invj(y);}
inline J Hc(const J&q,const J&Q){
 I h=hc(q.v,Q.v), w=expI(q.v-Q.v);
 I a=h+1-(1+Q.v)/q.v,b=(h+1+w/Q.v)/(1+Q.v);
 I aa=a+(1+Q.v)/sq(q.v), ab=b-inv(q.v), bb=-w/sq(Q.v);
 J y(h);
 for(int i=0;i<3;i++){
  y.g[i]=a*q.g[i]+b*Q.g[i];
  for(int j=0;j<=i;j++)y.h[i][j]=a*q.h[i][j]+b*Q.h[i][j]+aa*q.g[i]*q.g[j]+bb*Q.g[i]*Q.g[j]+ab*(q.g[i]*Q.g[j]+Q.g[i]*q.g[j]);
 }
 return y;
}
inline J beta(const J&u){
 I v(expI(-u.v).l,1);
 return unary(u,v,-v*.5,v/3);
}
struct Integrals {J e,z;};
inline Integrals integrate(I q0,I a0,I Q0,I end,int bins){
 auto q=J::coordinate(q0,0),a=J::coordinate(a0,1),Q=J::coordinate(Q0,2);
 J Z=q+a;Z.v=cap(Z.v,end);
 J H=Hc(Z,Q),d0=0,j=0,D=0;
 for(int i=0;i<bins;i++){
  I t=I(i,i+1)/bins;
  I w=I(2*i+1)/(2*bins*bins);
  I b=w-I(3*i*i+3*i+1)/(3*bins*bins*bins);
  J y=q+a*t;
  y.v=cap(y.v,I(q.v.l,Z.v.h));
  J r=invj(y);
  j=j+b*r;
  d0=d0+w*beta(a*t)*((1+Q)*r-1-H);
  D=D+w*((1+y)*Hc(y,Q)+y-Q);
 }
 J err=((1-Q)*.5+(1+Q)*a*j)/(q*Z)+d0;
 return {err,D};
}
}
