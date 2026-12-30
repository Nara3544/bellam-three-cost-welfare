#pragma once
#include "uniform.hpp"
#include "mesh.hpp"
using Mat=std::vector<Vec>;
struct Segment:Box {
 int n;
 Vec a,q,p,y,P,U,H,E,T,W,R,J,X;
 Mesh bounds;
 Segment(const Mesh& m):n(m.n),a(m.a),q(m.q),p(m.p),y(m.y),P(n+1),U(n+1),H(n+1),E(n+1),T(n+1),W(n+1),R(n+1),J(n+1),X(n+1),bounds(Chamber{},n){}
 bool setup(I r_,I A_,I K_){
  I ss=0;P[0]=1;
  for(int i=0;i<n;i++){
   ss=ss+excess(a[i]);X[i+1]=ss;
   P[i+1]=P[i]*(1-a[i]);if(!P[i+1].cut(expI(-p[i+1]-ss)))return false;
  }
  I tot=ss;I u=A_/n;
  if(!tot.low((n*excess(u)).l))return false;
  init(r_,A_,K_,tot,I(1,100));
  Mesh& b=bounds;
  b.z.r=r_;b.z.A=A_;b.z.Q=Q;b.z.h=h;b.z.x=tot;
  b.q=q;b.a=a;b.P=P;b.y=y;b.p=p;b.extras=X;
  b.H[n]=b.E[n]=b.M2[n]=0;
  if(!b.suffix(false))return false;
  H=b.H;E=b.E;T=b.M2;
  for(int i=n-1;i>=0;i--){
   I z=a[i],s((P[n]/P[i+1]).l,1);
   W[i]=cube(1-z)*W[i+1]+3*z*sq(1-z)*T[i+1]+3*sq(z)*(1-z)*E[i+1]+cube(z)*H[i+1]+cube(z*s)*b.W[i];
   if(!W[i].high(((1-P[n]/P[i])*T[i]).h))return false;
   if(E[i].h>1.e-100&&!W[i].low((sq(T[i])/E[i].h).l))return false;
  }
  init(r_,A_,K_,tot,b.z.h);
  return true;
 }
};
struct Driver{
 Segment g;
 int n,N,v;
 int L;
 Vec hD,dP,dT;
 Mat ds;
 Mat m;
 Driver(const Mesh&b,int bins,int verbose):g(b),n(b.n),N(n+2),v(verbose),L(bins),
    hD(L),dP(L),dT(L),ds(N,Vec(L)),m(N,Vec(N)){}
 I unit(int i,int j){return i==j?1:0;}
 I eta(int i,int j)const{
  double alpha=double(i)/n;
  if(j==0)return I(1)-alpha;
  if(j==1)return alpha;
  return I((j-2)<i?1:0)-alpha;
 }
 I arg(int k)const{return I(k,k+1)/L;}
 I read(const Vec& bin,I t)const{
  int f=max(0,int((t*L).l));
  int to=min(L-1,int((t*L).h));
  f=min(f,L-1);to=max(0,to);
  I x=bin[f];for(int i=f+1;i<=to;i++)x=hull(x,bin[i]);
  return x;
 }
 Vec haz(int i){
  Vec d(N);for(int j=0;j<N;j++)d[j]=eta(i,j);
  return d;
 }
 void add(I c,const Vec&x,const Vec&y){
  for(int j=0;j<N;j++)for(int k=0;k<=j;k++)
    m[j][k]=m[j][k]+c*(x[j]*y[k]+x[k]*y[j]);
 }
 void row(int j,I c,const Vec&y){
  for(int k=0;k<N;k++){
   auto &z=m[max(j,k)][min(j,k)];z=z+(j==k?2.:1.)*c*y[k];
  }
 }
 bool build(){
  Vec l(N);for(int i=0;i<n;i++)l[2+i]=g.a[i]/(1-g.a[i]);
  m[0][0]=g.rr;m[1][0]=g.re;
  row(0,g.Tr,l);row(1,g.Te,l);add(g.Ch*.5,l,l);
  I R=g.d;
  Vec rt(N);rt[0]=g.dr;rt[1]=g.de;
  for(int j=2;j<N;j++)rt[j]=g.C*l[j];
  for(int i=0;i<n;i++){
   I a=g.a[i],q=g.q[i],Z=g.q[i+1],K=g.K;
   I D=read(hD,I(0,1)),Dp=read(dP,I(0,1)),Dpp=read(dT,I(0,1));
   I tmax=1-g.P[n]/g.P[i+1];if(i+1==n)tmax=0;
   Measure l{g.H[i+1],g.E[i+1],g.T[i+1],g.W[i+1],tmax.h};
   Model mo{q,a,K,R,D,Dp,Dpp};
   Cell c=local(mo,l);c.e=c.e+g.Ch/sq(1-a);
   auto et=haz(i);Vec y(N);
   for(int j=0;j<N;j++)y[j]=(a/q)*et[j];
   m[i+2][i+2]=m[i+2][i+2]+c.e;
   row(i+2,c.g,y);add(.5*c.h,y,y);
   Cell fix=local({q,a,0,0,1,0,0},l);
   Vec i1(N),u1(N);
   for(int j=0;j<N;j++){
    I z=read(ds[j],I(0,1));
    double r=(z-z.mid()).mag();
    i1[j]=a*(c.ir*rt[j]+z.mid()*fix.valI+r*c.id);
    // need q*U, not E or G
    u1[j]=a*(c.ur*rt[j]+z.mid()*fix.valU+r*c.ud);
   }
   row(i+2,1,i1);add(-1,y,u1);
   if(v>=2){
    printf("i%d ",i);for(I z:{q,a,R,D,Dp,Dpp,c.e,c.g,c.h})z.print();puts("");
   }
   Vec dij(L),duj(L),dnew(L),pnew(L),snew(L);
   Mat dsn(N,Vec(L));
   for(int k=0;k<L;k++){
    I t=arg(k),s=1-t,x=a*s,dr=q+x,T=t*(1-a)+a;
    I r0=R-x*(q+x*.5)*read(hD,I(0,x.h));
    if(r0.l<0)return false;
    I d0=read(hD,x),d1=read(dP,x),d2=read(dT,x);
    I G=2*sq(a)*Z/cube(dr);
    dnew[k]=sq(1-a)*read(hD,T)+G*r0+cube(a)*t*d0/dr;
    pnew[k]=cube(1-a)*read(dP,T)+cube(a)*(3*Z*d0/sq(dr)+6*Z*r0/powi(dr,4)-a*t*d1/dr);
    snew[k]=powi(1-a,4)*read(dT,T)+powi(a,4)*Z*(-4*d1/sq(dr)+12*d0/cube(dr)+24*r0/powi(dr,5))+powi(a,5)*t*d2/dr;
    auto ju=iu(mo,t);dij[k]=-ju.I0.dtt;duj[k]=-q*ju.U0.dtt;
    for(int j=0;j<N;j++){
     I rx=rt[j]-x*(q+x*.5)*read(ds[j],I(0,x.h));
     I d=sq(1-a)*read(ds[j],T)+G*rx+cube(a)*t*read(ds[j],x)/dr;
     dsn[j][k]=d+a*(y[j]*duj[k]-unit(i+2,j)*dij[k]);
    }
   }
   for(int j=0;j<N;j++){
    I rx=rt[j]-a*(q+a*.5)*read(ds[j],I(0,a.h));
    rt[j]=(1-a)*rx+a*(y[j]*c.ru-unit(i+2,j)*c.ri);
   }
   R=(1-a)*(R-a*(q+a*.5)*read(hD,I(0,a.h)))+K*a*Z;
   hD=dnew;dP=pnew;dT=snew;ds=std::move(dsn);
  }
  auto avg=[&](const Vec& d){
   I s=0;for(int i=0;i<L;i++)s=s+(2*(L-i)-1)*d[i];
   return s/(L*L);
  };
  g.terminal(R,avg(hD));m[1][1]=m[1][1]+g.ee;
  Vec zz(N);
  for(int j=0;j<N;j++){
   I z=(rt[j]/g.Q-avg(ds[j])*.5)/(1+g.Q);
   if(j==0)z=z-g.P.back()*g.dr/(g.Q*(1+g.Q));
   if(j==1)z=z-g.P.back()*g.de/(g.Q*(1+g.Q));
   zz[j]=z;
  }
  row(1,1,zz);
  for(int j=0;j<N;j++)for(int k=0;k<j;k++)m[k][j]=m[j][k];
  return true;
 }
};
