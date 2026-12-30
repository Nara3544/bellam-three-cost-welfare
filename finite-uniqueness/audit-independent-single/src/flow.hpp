#pragma once
#include "width.hpp"
#include "end.hpp"
// Optional bounds on the O(1/m) defects at a minimizer. No use on
// segments between minimizers. See FLOW.md.
struct Flow:Grid {
 I rho; // inverse rank count
 int n;
 Vec alpha,Df,Uf,Ef;
 I aFirst,aLast,x1,xi1,gamma1,rc1,D1;

 Flow(Bound b,I r_,I A_,I K_,I h,int div):Grid(b,r_,A_,K_,div,0),rho(h),n(count),alpha(n),Df(n),Uf(n),Ef(n){second();prefix();}
 I idx(const Vec&v,I loc)const{
  int a=endcell(loc.l),b=endcell(loc.h);
  need(a>=0&&b>=a&&b<n,"flow cell");
  I x=v[a];for(int i=a+1;i<=b;i++)x=hull(x,v[i]);return x;
 }
 I guaranteed(int i)const{return pospart(I(min(g[i+1],Q.l))-max(g[i],r.h));}
 void alphas(){
  Vec shape(n);std::vector<bool> live(n);
  for(int i=0;i<n;i++){
   auto&o=s[i];I q=o.q,u=o.a,Z=after(q,u),v=bd.step(Z,r,A),E=after(Z,v);
   auto l=measure(i,E,endcell(E.h));
   Pair z{q,Z,u,v,o.U,o.D,K,Ch,l.h,l.m,l.t2};
   I c=I(1,5)/6;
   if(!project_pair(z,c,l.t3,I(0,l.tau),bd.bet,bd.bet))c=I(1,5)/6;
   I d((I(c.l)/(1+bd.bet)).l,c.h);
   for(int j=i;j<=o.end;j++){shape[j]=live[j]?hull(shape[j],d):d;live[j]=true;}
  }
  Vec left(n),ratio(n);
  I f=0;
  for(int i=0;i<n;i++){
   ratio[i]=expI(shape[i]*logI(I(g[i+1])/g[i]));
   I z=ratio[i]*f;
   left[i]={f.l,(z+ratio[i]*width(i)).h};
   f={ (z+guaranteed(i)).l,left[i].h};
  }
  I b=0;
  for(int i=n-1;i>=0;i--){
   I right((b/ratio[i]).l,(b+width(i)).h);
   b={ ((b+guaranteed(i))/ratio[i]).l,(b/ratio[i]+width(i)).h};
   I v=(left[i]+right)/(1-rho*(1+bd.bet)*bd.L*.5);
   // If a cell represents no rank, do not use contradictory caps.
   if(!v.cut(I(1,4)/5))v=I(1,4)/5;
   alpha[i]=v;
  }
  aFirst=idx(alpha,r);aLast=idx(alpha,after(Q,-rho*I(1,4)/5));
 }
 // Integral over physical cells with uncertain r,Q. At every step
 // the rate holds throughout the step; hull if a cell has multiple sources.
 void set(Vec &rate,std::vector<bool>&live,int i,I a,I val)const{
  int k=endcell((s[i].q+a).h);
  for(int j=i;j<=k;j++){rate[j]=live[j]?hull(rate[j],val):val;live[j]=true;}
 }
 I length(int i)const{return {guaranteed(i).l,width(i).h};}
 I acc(const Vec&rate,Vec&out,int mode){
  I z=0;
  for(int j=0;j<n;j++){
   int i=mode<0?n-1-j:j;
   I f=width(i)*rate[i];
   I e=expI(-mode*pospart(s[i].q-r));
   I a=(z+hull(0,f))*e;
   out[i]=mode==1?a:nonneg(a);
   z=z+length(i)*rate[i];
  }
  return z;
 }
 void defects(){
  Vec ad(n),ac(n),ae(n),ag(n),ax(n);std::vector<bool> vd(n),vc(n),ve(n),vg(n),vx(n);
  I x0=x;
  for(int i=0;i<n;i++){
   auto&o=s[i];I q=o.q,a=nonneg(alpha[i]*rho),Z=after(q,I(0,a.h));
   I y(0,a.h); // independent ranges for a*t and a*(1-t)
   I U=o.U-y*(q+y*.5)*o.D;
   I source=2*Z*U/cube(q+y)+y*o.D/(q+y);
   set(ad,vd,i,a,alpha[i]*source*expI(2*(pospart(Z-r)-x0)));
   set(ax,vx,i,a,alpha[i]*(.5+a*I(1,inv(1-a).h)/3));
   auto l=measure(i,Z,endcell(Z.h));
   I t=a/Z,om=.5+t*I(1,inv(1-t).h)/6;
   I w1=-a*I(1,inv(1-t).h)*I((I(1)/6-a/24).l,(I(1)/6).h);
   I w0=.5-a/6+sq(a)*I(0,1)/24;
   I T=l.t2+t*l.t3/(1-t*I(0,l.tau));
   I h0=hc(Z,Q);
   I corr=(1+Q)*((1+q)*om+q*w1)-Q-q*Z*(1+h0)*w0+(1-t)*T;
   set(ae,ve,i,a,alpha[i]*corr/(q*Z)*expI(-pospart(q-r)-x0));
  }
  Vec tmp(n);x1=acc(ax,tmp,0);xi1=acc(ae,Ef,-1);
  acc(ad,Df,2);
  for(int i=0;i<n;i++){
   auto&o=s[i];I q=o.q,a=nonneg(alpha[i]*rho),Z=after(q,I(0,a.h));
   I w0=.5-a/6+sq(a)*I(0,1)/24;
   I corr=K-(d+K*(1-r))*expI(-pospart(q-r))*w0;
   I p=alpha[i]*corr-(1-a)*(q+.5*a)*Df[i];
   set(ac,vc,i,a,p*expI(pospart(Z-r)-x0));
   I t=hull(q,Z);
   I zeta=pospart((1+t)*hc(t,Q)-(Q-t));
   set(ag,vg,i,a,Z*idx(Ef,Z)+alpha[i]*zeta*.5);
  }
  acc(ac,Uf,1);gamma1=acc(ag,tmp,0);
  I loc=after(Q,-rho*aLast);
  rc1=idx(Uf,loc);D1=idx(Df,loc);
 }
 endbox::Point parameters()const{
  I u=rho*aFirst,v=rho*aLast;
  I z0=after(r,u),t=u/z0;
  int i=endcell(r.l);
  auto l=measure(i,z0,endcell(z0.h));I m=I(0,l.tau);
  I w2=sq(t)*(l.t2+t*l.t3/(1-t*m));
  I w3=2*t*l.t2+sq(t)*l.t3*(3-2*t*m)/sq(1-t*m);
  return {r,A,K,u,v,x1*rho,xi1*rho,gamma1*rho,rc1*rho,D1*rho*.5,w2,w3};
 }
};
