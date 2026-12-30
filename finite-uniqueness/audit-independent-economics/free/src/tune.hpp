#pragma once
#include "precise.hpp"
namespace cert {
// Floating-point starting point only. The bound is always recomputed by precise_witness.
struct FitJet {
 double v,d;
 FitJet(double v=0,double d=0):v(v),d(d){}
};
inline FitJet operator-(FitJet x, FitJet y){return {x.v-y.v,x.d-y.d};}
inline FitJet operator+(FitJet x, FitJet y){return {x.v+y.v,x.d+y.d};}
inline FitJet operator*(FitJet x, FitJet y){return {x.v*y.v,x.d*y.v+x.v*y.d};}
inline FitJet operator/(FitJet x,FitJet y){double a=x.v/y.v;return {a,(x.d-y.d*a)/y.v};}
template<int N=6> struct Fit{
 using J=FitJet;
 using V=std::array<J,N+1>;
 double r,k;
 int m;
 std::vector<double> a,q,g;
 std::vector<V> u;
 static V prev(V v,J x,J b){
    J w=b/(x+b);
    std::array<J,N+1> h{},p{},b1{},b2{};
    std::array<int,N+1> bin{};bin[0]=1;
    for(int i=N-1;i>=0;i--)h[i]=v[i+1]+w*h[i+1];
    p[0]=v[0]+b/x+w*h[0];
    b1[0]=b2[0]=1.;
    for(int n=1;n<=N;n++){
       b1[n]=b1[n-1]*b;b2[n]=b2[n-1]*(1-b);
       for(int j=n;j>0;j--)bin[j]+=bin[j-1];
       J t=0,y=0;
       for(int j=0;j<=n;j++){
          t=t+bin[j]*b1[n-j]*b2[j]*v[j];
          y=y+((j%2)?-bin[j]:bin[j])*h[j];
       }
       p[n]=t+b1[n]*w*y;
    }
    return p;
 }
 explicit Fit(int n):m(n),q(m+1),g(m+1),u(m+1){auto y=seed(m);r=y.first;a=y.second;}
 void gradient(){
   double C=1+r;q[0]=r;
   for(int i=0;i<m;i++){q[i+1]=q[i]+a[i];C/=1-a[i];}
   double S=1+q[m],d=C-S,G=0;
   u[m]={};
   for(int i=m-1;i>=0;i--){
      u[i]=prev(u[i+1],q[i],a[i]);
      G+=a[i]*(1+u[i+1][1].v);
   }
   double h=1+u[0][0].v;
   k=(S+d*h)/G;
   std::array<double,N+1> lam{},nx{};
   lam[0]=d;
   for(int i=0;i<=m;i++)g[i]=0;
   g[m]=1-h;g[0]=C*h/(1+r);
   for(int i=0;i<m;i++){
     auto val=[&](int j)->double{
       V v=u[i+1];if(j>=0)v[j].d=1;
       V w=prev(v,J(q[i],j==-1),J(a[i],j==-2));
       double s=0;for(int t=0;t<=N;t++)s+=lam[t]*w[t].d;
       return s;
     };
     double ga=C*h/(1-a[i])-k*(1+u[i+1][1].v)+val(-2);
     g[i]+=val(-1)-ga;g[i+1]+=ga;
     for(int j=0;j<=N;j++)nx[j]=val(j);
     nx[1]-=k*a[i];lam=nx;
   }
 }
 // Inexact preconditioned conjugate gradient in r,Q and mesh steps with sum constraint.
 void solve(int n=24){
    std::vector<double> dir(m+1);
    double last=1;
    for(int t=0;t<n;t++){
       gradient();

       std::vector<double> y(m),u(m);
       double mean=0,tot=0;
       for(int i=m-1;i>=0;i--){
          y[i]=(i+1==m?0:y[i+1])+g[i+1];
          u[i]=1/(8.+.19/(q[i]*q[i]));
          mean+=u[i]*y[i];tot+=u[i];
       }
       mean/=tot;
       double p=g[0]+y[0]-mean;
       double dr=(p+mean)*.018, dQ=(mean+11*dr)*.092;
       dr=(p+11*dQ)/65;
       double slope=p*dr+mean*dQ;
       std::vector<double> w(m+1);
       w[0]=dr;
       for(int i=0;i<m;i++){
          w[i+1]=u[i]*(y[i]-mean)+(dQ-dr)*u[i]/tot;
          slope+=u[i]*(y[i]-mean)*(y[i]-mean);
       }
       if(slope<1e-21)break;
       double b=t&&t%6?min(.20,slope/last):0.;
       last=slope;
       for(int i=0;i<=m;i++)dir[i]=w[i]+b*dir[i];
       r-=.46*dir[0];for(int i=0;i<m;i++)a[i]-=.46*dir[i+1];
    }
    gradient();
 }
};
}
