// Project the output of each exact row on powers through degree D.
// The discarded part and derivatives are bounded separately in VALUES.md.
#pragma once
#include <vector>
#include <algorithm>
#include <cmath>
#include <utility>
template<class F> struct Polys {
 int n,D;
 std::vector<F> z,first,second,invq,shift,coef,powers,mu,xi,adj,buf,temp;
 F C,Q,d,T,G;
 // z[0]=r, z[i]=a_i (i>0). The gradient is for T=1+Q-W_m(1), K fixed.
 std::vector<F> grad;
 Polys(int n_,int d_):n(n_),D(d_),z(n+1),first((D+1)*(n+1)),second(first.size()),
    invq(n+1),shift(first.size()),coef(first.size()),powers(2*D+2),
    mu(D+1),xi(D+1),adj(D+1),buf(D+1),temp(D+1),grad(n+1){}
 void prepare(){
  F p=1;
  Q=z[0];
  for(int i=1;i<=n;i++){
   F a=z[i],u=1-a;
   Q=Q+a;invq[i]=F(1)/Q;p=p*u;
   F *A=&first[i*(D+1)],*B=&second[i*(D+1)];
   A[0]=1;B[0]=1;
   for(int j=1;j<=D;j++){A[j]=A[j-1]*u;B[j]=B[j-1]*(-a);}
  }
  C=(1+z[0])/p;d=C-1-Q;
 }
 void forward(F K){
  std::fill(buf.begin(),buf.end(),F(0));buf[0]=-d;
  for(int i=1;i<=n;i++){
   F a=z[i],r=invq[i];
   F *A=&first[i*(D+1)],*B=&second[i*(D+1)],*b=&shift[i*(D+1)],*c=&coef[i*(D+1)];
   // In-place Taylor shift by a; b_j=W^{(j)}(a)/j!.
   for(int j=D-1;j>=0;j--)for(int k=j;k<D;k++)buf[k]=buf[k]+a*buf[k+1];
   std::copy(buf.begin(),buf.end(),b);
   c[0]=b[0]*r;
   for(int j=1;j<D;j++)c[j]=(B[j]*b[j]+a*c[j-1])*r;
   buf[1]=A[1]*b[1]+a*(c[0]+K);
   for(int j=2;j<=D;j++)buf[j]=A[j]*b[j]+a*c[j-1];
  }
  F w=0;
  for(auto t:buf)w=w+t;
  T=1+Q-w;
 }
 void backward(F K){
  std::fill(mu.begin(),mu.end(),F(1));
  F dq=0;G=0;
  for(int i=n;i>=1;i--){
   F a=z[i],r=invq[i];
   F *A=&first[i*(D+1)],*B=&second[i*(D+1)],*b=&shift[i*(D+1)],*c=&coef[i*(D+1)];
   G=G+a*mu[1];
   xi[D]=0;
   for(int j=D-1;j>=0;j--)xi[j]=(a*r)*(mu[j+1]+xi[j+1]);
   F da=K*mu[1],dz=0;
   for(int j=0;j<=D;j++)adj[j]=mu[j]*A[j]+xi[j]*B[j];
   for(int j=0;j<D;j++){
    // (1) differentiate the Taylor shift and both scalings,
    // (2) the outside factor a and the numerator of the quotient.
    da=da+((adj[j]-mu[j+1]*A[j]-xi[j+1]*B[j])*b[j+1])*(j+1)
           +(mu[j+1]+xi[j+1])*c[j];
    dz=dz-xi[j]*c[j];
   }
   // z in the denominator is q_i=r+a_1+...+a_i.
   dq=dq+dz;grad[i]=1-dq-da;
   // Transpose of the in-place Taylor shift.
   for(int j=0;j<D;j++)for(int k=D;k>j;k--)adj[k]=adj[k]+a*adj[k-1];
   mu.swap(adj);
  }
  grad[0]=1-dq+mu[0]*(C/(1+z[0])-1);
  for(int i=1;i<=n;i++)grad[i]=grad[i]+mu[0]*(C/(1-z[i])-1);
 }
};
