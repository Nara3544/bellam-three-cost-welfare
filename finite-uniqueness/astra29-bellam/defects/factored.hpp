// Test only. Factorise A-I-aB before differentiating. This gives
// a second set of formulas against which to check the generated ones.
#pragma once
#include "dual.hpp"
#include "quadrature.hpp"
namespace moment_ad {
using defect_ad::J;
inline Mat operator*(const Mat&x,const Mat&y){
 Mat z{};
 for(int i=H;i<N;i++)for(int j=H;j<G;j++)if(!zero(x[i][j])){
  for(int k=0;k<G;k++)if(!zero(y[j][k]))z[i][k]=z[i][k]+x[i][j]*y[j][k];
 }
 return z;
}
inline Mat operator+(const Mat&x,const Mat&y){
 Mat z{};
 for(int i=H;i<N;i++)for(int j=0;j<G;j++)if(!zero(x[i][j])||!zero(y[i][j]))z[i][j]=x[i][j]+y[i][j];
 return z;
}
inline Mat operator-(const Mat&x,const Mat&y){
 Mat z{};
 for(int i=H;i<N;i++)for(int j=0;j<G;j++)if(!zero(x[i][j])||!zero(y[i][j]))z[i][j]=x[i][j]-y[i][j];
 return z;
}
inline Mat operator*(I d,const Mat&x){
 Mat z{};for(int i=H;i<N;i++)for(int j=0;j<G;j++)if(!zero(x[i][j]))z[i][j]=d*x[i][j];
 return z;
}
inline Mat generator(I q){
 Mat b{};
 b[H][0]=inv(q)-1;b[H][1]=inv(q);b[H][H]=-1;
 b[3][0]=-2*q;b[3][1]=2;b[3][H]=-2*q;b[3][3]=-2;
 for(int j=3;j<=D;j++){b[j+1][j]=j;b[j+1][j+1]=-j;}
 b[G][0]=1-q;b[G][1]=1;b[G][H]=-q;
 return b;
}
inline Mat difference(I q,I Q){
 Mat b{};
 b[H][0]=b[H][1]=-inv(q*Q);
 b[3][0]=b[3][H]=-2;b[G][0]=b[G][H]=-1;
 return b;
}
inline Mat curvature(I x){Mat b{};b[H][0]=b[H][1]=x;return b;}
constexpr int choose(int n,int j){
 int x=1;for(int i=1;i<=j;i++)x=x*(n+1-i)/i;return x;
}
struct Local {
 Mat J0{},Ja{},Jq{},Jaa{},Jaq{},Jqq{};
 void put(int i,int j,const J&v){
  J0[i][j]=v.v;Ja[i][j]=v.g[1];Jq[i][j]=v.g[0];
  Jaa[i][j]=v.h[1][1];Jaq[i][j]=v.h[1][0];Jqq[i][j]=v.h[0][0];
 }
 Local(I q0,I a0){
  J q=J::coordinate(q0,0),a=J::coordinate(a0,1),Z=q+a,s=defect_ad::invj(Z),b=a*s;
  J aa[D+1],bb[D+1];aa[0]=bb[0]=1;
  for(int i=1;i<=D;i++){aa[i]=aa[i-1]*a;bb[i]=bb[i-1]*b;}
  // A = Id + a B(q) + a^2 J. Directly form the entries of J.
  put(H,1,-1/(q*Z));
  for(int j=2;j<=D;j++)put(H,j+1,bb[j-2]*s*s);
  put(G,0,-1);put(G,H,-1);
  for(int n=2;n<=D;n++){
   J u[D+1]{};
   for(int l=2;l<=n;l++){
    J c=choose(n,l)*aa[l-2];
    for(int k=0;k<=l;k++)u[n-l+k]=u[n-l+k]+(k%2?-choose(l,k):choose(l,k))*c;
   }
   for(int l=0;l<=n;l++){
    J c=(l%2?-choose(n,l):choose(n,l))*aa[n-2];
    for(int j=l+1;j<=D;j++)u[j]=u[j]+c*bb[j-l];
   }
   J w=(n==2?-2:0)-Z*u[1];
   put(n+1,0,w);put(n+1,1,u[1]);put(n+1,H,w+u[0]);
   for(int j=2;j<=D;j++)put(n+1,j+1,u[j]);
  }
 }
};
struct Variations {
 Mat R,S,E,F,T;
 explicit Variations(I q,I a){
  I Z=q+a;
  Mat b=generator(q),h=generator(Z),bp=difference(q,q),hp=difference(Z,Z),l=difference(q,Z);
  Mat k=curvature(inv(sq(q)*Z)),lq=curvature((q+Z)/sq(q*Z)),la=curvature(inv(q*sq(Z)));
  Mat kq=curvature(-(q+2*Z)/(cube(q)*sq(Z)));
  Local data(q,a);
  auto &j=data.J0,&ja=data.Ja,&jq=data.Jq;
  R=2*j+a*ja-l-b*h-a*(j*h);
  S=jq-k+b*j-b*l-j*h;
  Mat ra=3*ja+a*data.Jaa-la-b*hp-j*h-a*(ja*h+j*hp);
  Mat rq=2*jq+a*data.Jaq-lq-bp*h-b*hp-a*(jq*h+j*hp);
  Mat sq0=data.Jqq-kq+bp*j+b*jq-bp*l-b*lq-jq*h-j*hp;
  E=R+a*(ra-R*h);
  F=q*(rq+b*R-R*h);
  T=sq(q)*(sq0+b*S-S*h);
  S=q*S;
 }
};
}
