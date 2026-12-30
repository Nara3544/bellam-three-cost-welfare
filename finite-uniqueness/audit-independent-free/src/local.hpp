#pragma once
#include "finite.hpp"
#include "tune.hpp"
namespace cert {
struct Target{
 int m;I cap,r,Q,K;
 std::vector<I> a,q;
 double rr,qq,ar;
 Target(int n,double er=.001,double eq=.003,double ea=.03,double ek=.01):m(n),a(m),q(m+1),rr(er),qq(eq),ar(ea){
    Fit<> w(m);w.solve(35);cap=precise_witness(w.r,w.a);
    r=I(w.r)+pm(er);Q=I(w.q[m])+pm(eq);K=I((cap-ek).l,cap.h);
    require(r.l>0&&cap.l>4.0378,"target");
    q[0]=r;q[m]=Q;
    for(int i=0;i<m;i++)a[i]=I(w.a[i])*(1+pm(ea));
    for(int i=1;i<m;i++)q[i]=q[i-1]+a[i-1];
    for(int i=m-1;i>0;--i)q[i]=cut(q[i],q[i+1]-a[i]);
 }
 bool covers(const Flow &s)const{
   if(!s.r.subset(r)||!s.Q.subset(Q)||!s.k.subset(K))return false;
   for(int i=0;i<m;i++)if(!s.a[i].subset(a[i]))return false;
   return true;
 }
 void init(Flow &s)const{
    s.r=r;s.Q=Q;s.k=K;s.S=1+Q;s.A=Q-r;
    s.a=a;s.q=q;
    I x=0,cor=0,cmid=0,as=0;
    double avg=(Q.mid()-r.mid())/m,cent=avg/(1-avg);
    for(I b:a){
       I t=b.mid();as+=t;
       x+=xdef(b);
       cmid+=xdef(t);
       cor+=(t/(1-t)-cent)*(b-t)+.5*sq(b-t)/sq(1-b);
    }
    s.X=cut(x,cmid+cent*(s.A-as)+cor);
    s.C=(1+r)*expi(s.A+s.X);s.d=s.C-1-Q;
    require(r.l>0 && Q.h<.75 && s.A.l>0 && s.A.h<=1 && (s.S/r).h<100,"tube domain");
    for(I t:a)require(t.l>0&&t.h<1,"tube step");
    s.h=I(1,100);s.B=0;for(I b:a)s.B+=sq(b);
    require((K*r-s.d).l>0,"activation required on local box");
    for(int i=0;i<=m;i++){
      s.hh[i]=I(1,inf);s.M[i]=I(0,1);s.E[i]=I(0,inf);
      s.V[i]=I(0,1);s.EU[i]=I(-1,1);
      s.R[i]=s.P[i]=s.P1[i]=s.ER[i]=pm(inf);
    }
    s.hh[m]=1;
 }
 Tube tube()const{
   Tube t(m);
   Flow b(m);init(b);
   require(b.mass(false),"local mass");require(b.moments(),"local moments");
   t.r=b.r;t.Q=b.Q;t.k=b.k;t.C=b.C;t.d=b.d;t.h=b.h;
   for(int i=0;i<m;i++){
      I x=b.q[i],a=b.a[i],z=b.q[i+1];
      HCell c{{x,a,z,b.Q,b.C,b.h,b.d,b.k,b.R[i],b.P[i],b.hh[i+1]-1,b.M[i+1],b.V[i+1],b.maxsup(z)},b.P1[i]};
      if(i==m-1)c.T=0;
      Local f=c.local(10);
      t.t[i]={x,a,z,c.P,c.R,c.H,c.M,c.V,f,c};
   }
   return t;
 }
};
struct Verify{
 int n;Mat L;
 Verify(int m):n(m+2),L(n,Row(n)){}
 bool pd(const Dense &d,double scale,double penalty,double shift=.001){
   // on the constrained plane add lambda (rho-Y+sum w)^2.
   std::vector<double> a(n,scale);
   a[0]=.37;a[1]=1;
   Mat B(n,Row(n));
   for(int i=0;i<n;i++){
     I rad=0;
     for(int j=0;j<n;j++){
       I x=d.A[i][j],mid=x.mid();
       require(!x.empty()&&std::isfinite(x.l)&&std::isfinite(x.h),"dense");
       rad+=I((x-mid).mag())*a[j];
       B[i][j]=mid+((i==1)!=(j==1)?-penalty:penalty);
     }
     B[i][i]-=rad/a[i];
   }
   for(int i=0;i<n;i++){
     for(int j=0;j<=i;j++){
        double y=B[i][j].mid();
        for(int k=0;k<j;k++)y-=L[i][k].l*L[j][k].l;
        if(i==j){if(!(y>shift))return false;L[i][j]=std::sqrt(y-shift);}
        else L[i][j]=y/L[j][j].l;
     }
   }
   for(int i=0;i<n;i++){
     I s=0;
     for(int j=0;j<n;j++){
       I y=B[i][j];for(int k=0;k<=min(i,j);k++)y-=L[i][k]*L[j][k];
       if(j==i)s+=y;
       else s-=y.mag();
     }
     if(!(s.l>0))return false;
   }
   return true;
 }
 bool check(const Dense &d){
   for(double scale:{.21,.16,.27,.12,.32,.09})for(double p:{2.,10.,100.,1e3})if(pd(d,scale,p))return true;
   return false;
 }
};
}
