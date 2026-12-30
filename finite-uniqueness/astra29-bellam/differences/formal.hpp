#pragma once
#include "initial.hpp"
#include "ode.hpp"
#include <ctime>
namespace dif {
using Rows=std::vector<Fields>;
inline I conv(const Vec&f,const Vec&g,int n){
 I r;for(int i=0;i<=n;i++)r+=f[i]*g[n-i];
 return r;
}
inline int bin(int n,int k){
 req(n>=k&&k>=0&&n<=20,"matrix coefficient");
 return (int)choose[n][k];
}
struct Formal {
 int N,G,D;
 Matrix J;
 Vec r,Q,d,K,ell,E,C,mass,c,nu;
 Fields H,b,v,ib,Z,shv,iq;
 Rows w,lam,shlam,powb;
 std::vector<Rows> drift,back;
 Matrix lr,lQ;
 Formal(int n,int g,int degree,const Vec&z):N(n),G(g),D(degree),J(base(z).second){
  req(G>=0&&G<N&&D>=N+1&&D<=18&&depth>=2*N+6,"formal dimensions");
  r=Q=d=K=ell=E=C=mass=c=nu=Vec(N+1);
  r[0]=z[0];Q[0]=z[1];d[0]=z[2];K[0]=z[3];
  H=b=v=ib=Z=shv=Fields(N+1);
  w=lam=shlam=Rows(N+1,Fields(D+1));
  powb=Rows(N+2,Fields(N+1));powb[0][0]=1;
  drift=back=std::vector<Rows>(N+1,Rows(N+3));
  lr=lQ=Matrix(N+1,Vec(N+1));lr[0][0]=lQ[0][0]=1;
  iq=Fields(D+2);iq[0]=1;iq[1]=inv(coordinate());
  for(int j=2;j<=D+1;j++)iq[j]=iq[j-1]*iq[1];
 }
 int jt(int n)const{return depth-2*n;}
 void shifts(int n){
  if(!n)return;
  for(int j=1;j<=n;j++){
   lr[j][n]=lQ[j][n]=0;
   for(int a=1;a<=n;a++){lr[j][n]+=lr[j-1][n-a]*r[a];lQ[j][n]+=lQ[j-1][n-a]*Q[a];}
  }
 }
 I at(const Path&u,int n,bool right,int diff=0)const{
  // Coefficient n of u^(diff)(q0 + change) for diff=0,1.
  const Matrix&x=right?lQ:lr;
  I sum;
  for(int j=0;j<=n;j++)if(!x[j][n].zero())
    sum+=(right?u.right(j+diff):u.left(j+diff))*x[j][n]*(diff?j+1:1);
  return sum;
 }
 I end(const Fields&f,int n,bool right)const{
  I res;for(int i=0;i<=n;i++)res+=at(f[i],n-i,right);
  return res;
 }
 I end(const Rows&f,int n,int l,bool right,int diff=0)const{
  I res;for(int i=0;i<=n;i++)res+=at(f[i][l],n-i,right,diff);
  return res;
 }
 I integral(const Fields&f,int n)const{
  I z=f[n].integral();
  for(int i=0;i<n;i++)for(int j=1;j<=n-i;j++){
   z+=(lQ[j][n-i]*f[i].right(j-1)-lr[j][n-i]*f[i].left(j-1))/j;
  }
  return z;
 }
 // Coefficient B_j of a^j in B(q,a), j>=1.
 Fields matrix(const Fields&u,int j,bool adj=false)const{
  req(1<=j&&j<=D,"matrix order");Fields z(D+1);
  for(int l=j;l<=D;l++){
   if(!adj&&u[l].zero())continue;
   for(int a=0;a<=j;a++){
    int t=l-j+a,k=bin(l,j)*bin(j,a)*(a%2?-1:1);
    if(adj)z[l]=z[l]+k*u[t];
    else z[t]=z[t]+k*u[l];
   }
  }
  Path x;
  if(!adj){
   for(int l=0;l<j;l++)if(!u[l].zero())
     x=x+( (j-1-l)%2?-1:1 )*iq[j-l]*u[l];
   for(int a=0;a<j;a++)z[a+1]=z[a+1]+((a%2?-1:1)*bin(j-1,a))*x;
  }else{
   for(int a=0;a<j;a++)x=x+((a%2?-1:1)*bin(j-1,a))*u[a+1];
   for(int l=0;l<j;l++)z[l]=z[l]+((j-1-l)%2?-1:1)*iq[j-l]*x;
  }
  return z;
 }
 const Fields& forwardGap(int l,int j){
  auto&f=drift[l][j];
  if(f.empty())f=add(matrix(w[l],j),scale(-1,deriv(w[l],j)));
  return f;
 }
 const Fields& backwardGap(int l,int j){
  auto&f=back[l][j];
  if(f.empty()){
   f=deriv(lam[l],j);
   for(int u=0;u<j;u++)
    f=add(f,matrix(deriv(lam[l],u),j-u,true));
  }
  return f;
 }
 void forcing(int n,Fields&f,Fields&g){
  if(n==0)H[0]=1;
  for(int j=1;j<=n;j++)for(int l=0;l<=n-j;l++){
   auto&weight=powb[j][n-l];
   auto&x=forwardGap(l,j+1);
   for(int i=0;i<=n+1;i++)if(!x[i].zero())
      f[i]=f[i]+weight.trunc(jt(n)-1)*x[i];
   if(n<=G){
    auto&t=backwardGap(l,j+1);
    for(int i=0;i<=D;i++)g[i]=g[i]-weight.trunc(jt(n)-1)*t[i];
   }
   H[n]=H[n]+weight.trunc(jt(n))*(Path(l==0?1:0)-H[l].deriv(j))/(j+1);
  }
  H[n].tight();
 }
 I momentum(int n,bool right){
  I val;
  for(int j=0;j<=n;j++){
   val+=c[j]*end(H,n-j,right);
   for(int l=0;l<=D;l++)val-=end(lam,j,l,right)*end(w,n-j,l,right,1);
   if(j<n)val+=nu[j]*end(v,n-1-j,right);
  }
  return val;
 }
 Vec endpoints(int n,const Fields&f,const Fields&g){
  shifts(n);
  Vec y(n+2),p(D+1,n?0:1);
  y[0]=-d[n];
  for(int i=0;i<n;i++){
   for(int j=0;j<=i+1;j++)y[j]-=at(w[i][j],n-i,false);
   if(n<=G)for(int j=0;j<=D;j++)p[j]-=at(lam[i][j],n-i,true);
  }
  auto F=f;F[1]=F[1]+K[n];
  w[n]=evolve(y,F,jt(n),false);w[n].resize(D+1);
  if(n<=G)lam[n]=evolve(p,g,jt(n),true);
  ell[n]=integral(H,n);
  E[n]=0;
  if(!n)E[n]=exp(ell[n]);
  else for(int i=1;i<=n;i++)E[n]+=i*ell[i]*E[n-i]/n;
  C[n]=E[n]+conv(r,E,n);
  I t=(n?0:1)+Q[n];for(int i=0;i<=n+1;i++)t-=end(w,n,i,true);
  Vec out{C[n]-(n?0:1)-Q[n]-d[n],t};
  if(n<=G){
   mass[n]=end(lam,n,0,false);c[n]=conv(C,mass,n);
   out.push_back(conv(E,mass,n)-momentum(n,false));
   out.push_back((n?0:1)-mass[n]+momentum(n,true));
  }
  return out;
 }
 void state(int n){
  Fields f(D+1),g(D+1);forcing(n,f,g);
  auto res=endpoints(n,f,g);
  if(n){
   if(n<=G){
    auto delta=solve(J,res);
    r[n]=-delta[0];Q[n]=-delta[1];d[n]=-delta[2];K[n]=-delta[3];
   }else{
    auto delta=solve({{J[0][2],J[0][3]},{J[1][2],J[1][3]}},res);
    d[n]=-delta[0];K[n]=-delta[1];
   }
   res=endpoints(n,f,g);
  }
  for(const auto&x:res){if(!x.contains0()){x.print("residual ");puts("");}req(x.contains0(),"endpoint residual includes zero");}
  printf("order %2d ",n);r[n].print("r",7);Q[n].print(" Q",7);K[n].print(" K",11);
  printf(" width%.3g time%.3f\n",K[n].rad2(),std::clock()/double(CLOCKS_PER_SEC));
 }
 void makeZ(int n){
  shlam[n]=lam[n];
  for(int j=1;j<=n;j++)for(int l=0;l<=n-j;l++)
    shlam[n]=add(shlam[n],scale(powb[j][n-l].trunc(jt(n)-2),deriv(lam[l],j)));
  for(int j=0;j<=n;j++)for(int l=0;l<=n-j;l++){
    const auto&u=powb[j][n-l];
    if(u.zero())continue;
    Path z;
    for(int i=0;i<=l;i++){
     z=z+c[l-i]*(Path(i==0?1:0)-H[i].deriv(j+1))/(j+2)
           -dot(shlam[l-i],forwardGap(i,j+2));
    }
    Z[n]=Z[n]+(j+1)*u.trunc(jt(n)-2)*z;
  }
  Z[n].tight();
 }
 void mesh(int n){
  if(n<=G)makeZ(n);
  if(!n){
   Path sq=sqrt(Z[0]);I a=sq.integral();nu[0]=a*a;
   ib[0]=v[0]=shv[0]=inv(a)*sq;b[0]=a*inv(sq);
  }else{
   for(int l=1;l<n;l++)ib[n]=ib[n]-ib[0]*b[l]*ib[n-l];
   v[n]=ib[n];Path tail;
   for(int j=1;j<=n;j++)for(int l=0;l<=n-j;l++){
    auto k=powb[j][n-l].trunc(jt(n)-2)*v[l].deriv(j);
    v[n]=v[n]-k/(j+1);
    tail=tail+k;
   }
   Path base;
   if(n<=G){
    Path z=nu[0]*(v[n]+tail);
    for(int j=1;j<n;j++)z=z+nu[j]*shv[n-j];
    for(int j=0;j<n;j++)z=z-b[j]*Z[n-j];
    base=z*inv(Z[0])/2;
   }
   Path cost=base*ib[0]*ib[0];v[n]=v[n]-cost;
   I shift=integral(v,n);
   nu[n]=n<=G?2*nu[0]*shift:0;
   b[n]=base+shift*b[0];
   v[n]=v[n]-shift*ib[0];
   ib[n]=ib[n]-cost-shift*ib[0];
   shv[n]=v[n]+tail;
   b[n].tight();v[n].tight();
  }
  I test=integral(v,n);
  req((test-(n?0:1)).contains0(),"normalization");
  if(n<N)for(int j=1;j<=n+1;j++)
   for(int i=0;i<=n;i++)powb[j][n+1]=powb[j][n+1]+b[i]*powb[j-1][n-i];
  b[n].range().print("  b",5);v[n].range().print(" v",5);
  printf(" b_err%.2g jets%d time%.3f\n",b[n].maxerr(),b[n].j,std::clock()/double(CLOCKS_PER_SEC));
 }
 void produce(){for(int n=0;n<=N;n++){state(n);mesh(n);finish();}}
};
}
