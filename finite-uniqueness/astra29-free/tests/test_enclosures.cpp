#include "local.hpp"
#include "newton.hpp"
#include <iostream>
using namespace cert;
I emit(I a){
 require(!a.empty(),"empty test enclosure");
 std::printf("%a %a ",a.l,a.h);return a;
}
int main(int argc,char**){
 const bool skew=argc>1;
 int seq=0;
 int m;
 while(std::cin>>m){
   double vr,vk,rho,eps; std::cin>>vr>>vk>>rho>>eps;
   std::vector<double> a(m),w(m);
   for(auto&x:a)std::cin>>x;for(auto&x:w)std::cin>>x;
   Flow b(m);Tube t(m);
   ++seq;
   auto offset=[&](int j){return skew ? eps*((seq+3*j)%2?.8125:-.8125) : 0.;};
   b.r=I(vr)+offset(0)+pm(eps);b.k=I(vk)+offset(1)+pm(eps);b.q[0]=b.r;
   I realQ=vr;
   b.X=0;b.C=1+b.r;b.B=0;
   for(int i=0;i<m;i++){
      I c=a[i]*(I(1)+8*offset(i+4)+pm(8*eps));b.a[i]=c;realQ+=a[i];
      b.q[i+1]=b.q[i]+c;b.X+=xdef(c);b.C/=1-c;b.B+=sq(c);
   }
   b.Q=b.q[m]=cut(realQ+2*offset(2)+pm(2*eps),b.q[m]);b.A=b.Q-b.r;b.S=1+b.Q;b.d=b.C-b.S;
   if((b.k*b.r-b.d).l<=0){puts("skip");continue;}
   b.h=I(1,100);
   for(int i=0;i<=m;i++){
      b.hh[i]=I(1,100);b.M[i]=I(0,1);b.E[i]=I(0,100);
      b.V[i]=I(0,1);b.EU[i]=I(-1,1);
      b.R[i]=b.P[i]=b.P1[i]=b.ER[i]=pm(1e50);
      if(i<m){b.nu[i]=I(0,100);b.lrt[i]=b.crt[i]=b.zb[i]=b.wb[i]=pm(1e50);}
   }
   b.f[0]=I(.125)+offset(3)+pm(eps);
   b.hh[m]=1;
   require(b.mass(false)&&b.moments(),"state");
   t.r=b.r;t.Q=b.Q;t.d=b.d;t.C=b.C;t.k=b.k;t.h=b.h;
   I G=0,Y=rho;
   for(int i=0;i<m;i++){
      I x=b.q[i],a=b.a[i],z=b.q[i+1];
      HCell c{{x,a,z,b.Q,b.C,b.h,b.d,b.k,b.R[i],b.P[i],b.hh[i+1]-1,b.M[i+1],b.V[i+1],b.maxsup(z)},b.P1[i]};
      if(i==m-1)c.T=0;
      Local f=c.local(10);
      t.t[i]={x,a,z,c.P,c.R,c.H,c.M,c.V,f,c};
      G+=a*(1+b.M[i+1]);Y+=w[i];
      require(b.flux(i,2,2),"flux");
   }
   emit(b.S+b.d*b.h-b.k*G);
   Dense H(m);H.compute(t);
   Row dir={rho,Y};for(I u:w)dir.push_back(u);
   I cur=0;for(int i=0;i<m+2;i++)for(int j=0;j<m+2;j++)cur+=H.A[i][j]*dir[i]*dir[j];emit(cur);
   emit(precise_witness(vr,a));
   Contrast z;require(z.get(b),"contrast");emit(z.diff);
   for(int i=0;i<m;i++){
      auto &l=t.t[i].l;
      for(I y:{b.hh[i],b.M[i],b.V[i],b.R[i],l.E,l.G,l.H,l.K,l.L,b.zb[i],b.wb[i],b.crt[i],b.lrt[i]})emit(y);
   }
   TaylorFlux tf(b);tf.start();tf.left();tf.finish();
   auto &eq=tf.eq;
   std::vector<I> arg={I(vr),realQ,I(vk),I(.125)};for(double x:a)arg.push_back(I(x));
   I tail=0;
   for(int i=0;i<m+4;i++){
      AF &y=eq.f[i];I s=y.c+y.e;
      for(int j=0;j<m+4;j++)s+=y.b[j]*(arg[j]-I((j==0?b.r:j==1?b.Q:j==2?b.k:j==3?b.f[0]:b.a[j-4]).mid()));
      if(i>=3&&i<m+3){tail+=eq.diffe[i-3];s-=tail;}
      if(i==m+3)s+=tail;
      emit(s);
   }
   if(skew){
      eq.m=m+4;
      for(int row=0;row<3;row++){
        std::vector<double> wt(m+4);
        for(int i=0;i<m+4;i++)wt[i]=(row==0?1:row==1?(i%2?-1:1):((7*i+3)%13)-6);
        AF y=eq.linear(wt);
        I val=y.c+y.e;
        for(int j=0;j<m+4;j++){
           I variable=(j==0?b.r:j==1?b.Q:j==2?b.k:j==3?b.f[0]:b.a[j-4]);
           val+=y.b[j]*(arg[j]-I(variable.mid()));
        }
        emit(val);
      }
   }
   std::puts("");
 }
}
