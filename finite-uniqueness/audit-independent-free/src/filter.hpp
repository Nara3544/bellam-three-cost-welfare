#pragma once
#include "scalars.hpp"
namespace cert {
struct Metric {
 double lower;
 I factor;
 Metric(const Domain &D,double amax){
    require(amax<=.36,"a bound");
    require(D.Q.subset({.40,.89})&&D.beta.l>=1.019&&D.J.l>=.97&&D.r.l>=.022,"domain of metric");
    lower=-.155;
    if(D.Q.subset({.45,.83})&&D.r.l>=.029&&D.beta.l>=1.026&&D.J.l>=1.13)lower=-.025;
    if(D.Q.subset({.50,.75})&&D.r.l>=.042&&D.beta.l>=1.03&&D.J.l>=1.13)lower=.02;
    if(D.Q.subset({.54,.71})&&D.r.l>=.047&&D.beta.l>=1.037&&D.J.l>=1.22)lower=.075;
    factor=lower>=0?I(1):1+2*I(lower)*amax/D.J;
 }
};
inline I imetric(const Domain &D,I l,I h,int n){
 I result=0;
 for(int i=0;i<n;i++){
  I z=I(2*i+1)/(2*n);
  I x=(1-z)*l+z*h;
  I lam=D.lam(x);
  result+=root(pos(lam));
 }
 return result*(h-l)/n;
}
inline I coarseX(I A,I m){I a=A/m;return sq(A)/m*(.5+a*(I(1)/3+a*(.25+a/5)));}
inline I ea(I x){return x*(1+x*(.5+x/6));}
inline bool cap(Domain &D){
 if(D.F.l>0)return false;
 if(D.m.l>0){
  I x=coarseX(D.A,D.m);
  if((D.d0+D.C0*ea(x)-D.K*D.r).l>0||(D.F+D.C0*D.H*ea(x)).l>0)return false;
 }
 return true;
}
inline I Xmax(const Domain &D){
 I u=-D.F/(D.C0*D.H);
 I v=(D.K*D.r-D.d0)/D.C0;
 return logi(1+I(0,max(0.,min(u.h,v.h))));
}
struct ClockMetric {
 static constexpr int NB=64;
 I q[NB+1],pre[NB+1],post[NB+1],I0,v;
 I C,d,X,B,powercap,metricfactor;
 Domain &D;
 I integrate(int i,I l1,I l2)const {
   I s=I(2*i+1)/(2*NB);
   I mid=(1-s)*D.r+s*D.Q;
   I y=root(pos(D.lam(mid)));
   return I(y.l,(.5*(l1+l2)).h)*D.A/NB;
 }
 bool init(){
   Metric M(D,.36);
   metricfactor=M.factor;
   I al=root(pos(D.lam(D.r)));
   q[0]=D.r;pre[0]=post[NB]=0;
   I amt[NB];
   for(int j=0;j<NB;++j){
     I w=I(j+1)/NB;
     q[j+1]=(1-w)*D.r+w*D.Q;
     I ar=root(pos(D.lam(q[j+1])));
     amt[j]=integrate(j,al,ar);
     pre[j+1]=pre[j]+amt[j];
     al=ar;
   }
   for(int j=NB;j-->0;)post[j]=post[j+1]+amt[j];
   I0=pre[NB];
   I n=D.m;
   I xmin=coarseX(D.A,n);
   I extra=D.C0*D.H*sq(xmin)*.5+D.K*max(0.,M.lower)*power(D.A,3)/sq(n);
   I U=(-D.F-extra)/M.factor;
   v=(U*n-sq(I0))/sq(I0);
   if(v.h<0)return false;
   v=pos(v);
   I Bmax=U/sq(al);
   B=I((sq(D.A)/n).l,Bmax.h);
   if(B.empty())return false;
   powercap=I(0,min(.36,((I0*(1+root(pos(v*(n-1)))))/(n*al)).h));
   X=I(xmin.l,min(Xmax(D).h,(B*(.5+powercap/(3*(1-powercap)))).h));
   if(X.empty())return false;
   I Cdelta=D.C0*(expi(X)-1);
   d=D.d0+Cdelta;C=D.S+d;
   return true;
 }
 ClockMetric(Domain &dd):D(dd){}
 I node(int j)const {
   I n=D.m,s=I(j)/n,t=1-s,w=root(pos(v*s*t));
   I u=s*I0+pm((w*I0).h),y=t*I0+pm((w*I0).h);
   auto test=[&](int k,int sign){return sign==1?(pre[k].h<u.l||post[k].l>y.h):(pre[k].l>u.h||post[k].h<y.l);};
   int a=0,b=NB;
   while(b-a>1){int k=(a+b)/2;if(test(k,1))a=k;else b=k;}
   int lo=a;
   a=0;b=NB;
   while(b-a>1){int k=(a+b)/2;if(test(k,-1))b=k;else a=k;}
   return I(q[lo].l,q[b].h);
 }
};
}
