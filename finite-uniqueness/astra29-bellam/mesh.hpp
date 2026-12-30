#pragma once
#include "projected.hpp"
#include "chart.hpp"
#include "defect.hpp"
#include "end.hpp"
struct Mesh:Chart{
 Chamber z;
 Vec a,q,b,p,y,P,H,W,E,R,D,Db,extras,M2; // 0-based steps, n+1 nodes
 Vec M3,Ecorr,rcorr,avgD,corrL;
 I Gcorr,root2,root3;
 Mesh(Chamber ch,int m):Chart(m),z(ch),a(n,I(0,.321)),q(n+1,I(.0149,1.33)),b(n-1,I(0,67.2)),p(n+1,I(0,1)),y(p),P(n+1,I(.33,1)),H(n+1,I(0,80)),W(n,I(0,80)),E(n+1,I(0,1)),R(n+1,I(0,10)),D(n+1,I(0,32)),Db(n+1,I(0,5000)),extras(n+1,I(0,1)),M2(n+1,I(0,1)),M3(M2),Ecorr(n+1,I(-80,80)),rcorr(n+1,I(-10,10)),avgD(n+1,I(0,2500)),corrL(n+1,I(-3500,3500)){avgD[0]=corrL[0]=0;M3[n]=Ecorr[n]=rcorr[0]=0;Gcorr=I(-10,10);root2=root3=I(0,100);}
 bool init(){
  I log=logI(1+z.A/z.r);
  for(int i=0;i<=n;i++){
   I t=I(i)/n;
   if(!q[i].low((z.r*expI(log*t)).l)||!q[i].high((z.r+t*z.A).h))return false;
   if(!p[i].low((z.r*(expI(log*t)-1)).l)||!p[i].high((t*z.A).h))return false;
   if(!y[i].low(((1-t)*z.A).l))return false;
   if(i<n){
    if(!a[i].cut(I(z.u.l,z.v.h)))return false;
    if(!a[i].high(((z.A-p[i])/(n-i)).h))return false;
   }
   if(i>0&&i<n&&!b[i-1].high(inv(q[i]).h))return false;
  }
  p[0]=0;y[n]=0;R[0]=z.d;D[0]=0;Db[0]=0;P[0]=1;H[n]=0;E[n]=0;M2[n]=0;extras[0]=0;
  return true;
 }
 bool shape(){ // extremal cumulative sums at fixed reciprocal differences
  I A=z.A;
  Vec lo(n),hi(n);
  for(int j=n-2;j>=0;--j){lo[j]=lo[j+1]+b[j].l;hi[j]=hi[j+1]+b[j].h;}
  auto solve=[&](const Vec& B, double mass){
   double l=1/mass,h=n/mass;
   for(int it=0;it<15;it++){
    double w=.5*(l+h),S=0;
    for(auto t:B)S+=1/(w+t.mid());
    if(S>mass)l=w;else h=w;
   }
   double w=.5*(l+h);
   for(int it=0;it<2;it++){
    double s=0,d=0;
    for(auto t:B){double v=1/(w+t.mid());s+=v;d+=v*v;}
    w+=(s-mass)/d;
   }
   // any positive w works; scale all reciprocal terms by bounding the root
   I s=0;for(auto t:B)s=s+inv(w+t);
   I factor=s/mass;
   I wI=hull(I(w),w+(factor-1)*(w+I(0,B[0].h)));
   // s/mass is an average of (w_true+B)/(w+B) with positive weights
   need(wI.low(inv(I(mass)).l),"root bound");
   return wI;
  };
  I ul=solve(hi,A.l),uh=solve(lo,A.h);
  I yl=solve(lo,A.l),yh=solve(hi,A.h);
  I pl=0,ph=0,sl=0,sh=0,xl=0,xh=0;
  for(int i=0;i<n;i++){
   pl=pl+inv(ul+hi[i]);ph=ph+inv(uh+lo[i]);
   sl=sl+inv(yl+lo[n-i-1]);sh=sh+inv(yh+hi[n-i-1]);
   if(!p[i+1].low(pl.l)||!p[i+1].high(ph.h)||!y[n-1-i].low(sl.l)||!y[n-1-i].high(sh.h))return false;
   xl=xl+excess(inv(yl+lo[i]));
   I tmp=inv(yh+hi[i]); if(tmp.h<.99)xh=xh+excess(tmp);else xh=I(2);
  }
  if(!z.x.low(xl.l)||!z.x.high(xh.h))return false;
  I sp=0,sm=0; Vec pre(n);
  for(int i=0;i<n-1;i++){sm=sm+b[i]*p[i+1];pre[i+1]=sm;}
  for(int i=n-1;i>=0;i--){
   I den=n+sp-pre[i];
   if(den.h<=0)return false;
   if(!a[i].low(dn(A.l/den.h)))return false;
   if(den.l>0&&!a[i].high(up(A.h/den.l)))return false;
   if(i>0)sp=sp+b[i-1]*y[i];
  }
  return refine(a,q,b);
 }
 bool tighten(){
  I A=z.A,r=z.r,Q=z.Q;
  if(!a[0].cut(z.u)||!a[n-1].cut(z.v))return false;
  I pp=0,ss=0;
  for(int i=0;i<n;i++){
   if(i>0&&!a[i].low(a[i-1].l))return false;
   if(i>0){I d=inv(a[i-1])-b[i-1]; if(d.h<=0 || !a[i].low(dn(1./d.h)))return false; if(d.l>0&&!a[i].high(up(1./d.l)))return false;}
   pp=pp+a[i];if(!p[i+1].cut(pp))return false;
   ss=ss+a[n-i-1];if(!y[n-i-1].cut(ss))return false;
  }
  for(int i=n-1;i>=0;--i){
   if(i<n-1){
    if(!a[i].cut(inv(inv(a[i+1])+b[i])))return false;
    if(!b[i].cut(inv(a[i])-inv(a[i+1])))return false;
   }
  }
  I P0=1,x0=0;
  for(int i=0;i<=n;i++){
   if(!p[i].cut(A-y[i])||!y[i].cut(A-p[i]))return false;
   if(!q[i].cut(r+p[i])||!q[i].cut(Q-y[i]))return false;
   if(!P[i].cut(P0)||!extras[i].cut(x0))return false;
   if(!P[i].cut(expI(-p[i]-extras[i])))return false;
   if(i<n){
    if(!a[i].high((y[i]/(n-i)).h))return false;
    if(i>0&&!a[i].low((p[i]/i).l))return false;
    if(!a[i].cut(p[i+1]-p[i])||!a[i].cut(y[i]-y[i+1]))return false;
    P0=P0*(1-a[i]);x0=x0+excess(a[i]);
   }
  }
  if(!z.x.cut(x0))return false;
  I sa=0;
  for(int i=n-1;i>=0;--i){
   sa=sa+excess(a[i]);
   if(!extras[i].cut(z.x-sa))return false;
   if(!P[i].cut(P[i+1]/(1-a[i])))return false;
  }
  if(!z.u.cut(a[0])||!z.v.cut(a[n-1]))return false;
  return true;
 }
 bool suffix(bool extra=true){
  I cor=0,Hc=0,gcor=0;
  for(int i=n-1;i>=0;--i){
   I u=a[i],j=q[i+1];double lo=(P[n]/P[i+1]).l;if(lo>1)return false;I s(lo,1);
   I w1=u*E[i+1]/(q[i]+u*s);
   if(!W[i].cut(w1))return false;
   I h=H[i+1]+u/q[i]+W[i];
   if(!h.cut((1-u)*H[i+1]+u/q[i]+u*y[i+1]/j+u*(1-s)*W[i]/j))return false;
   if(!h.low(logI(1+y[i]/q[i]).l)||!H[i].cut(h))return false;
   I Hnew=hc(q[i],z.Q),beta=u/q[i],wt=I((.5-u/6).l,.5);
   if(extra){
    I t=u/j;if(!t.cut(inv(1+X[i])))return false;
    auto [om,w0,w1]=coeff(u,t);
    I tau=1-s;
    I gj=inv(X[i]*(1+X[i]));if(!gj.cut(sq(u)/(q[i]*j)))return false;
    I T=M2[i+1]+t*M3[i+1]/(1-t*tau);
    I corr=(1+z.Q)*((1+q[i])*om+q[i]*w1)-z.Q-q[i]*j*(1+Hc)*w0+(1-t)*T;
    if(i==0){
     if(!root2.cut(sq(t)*T))return false;
     I r3=2*t*M2[1]+sq(t)*M3[1]*(3-2*t*tau)/sq(1-t*tau);
     if(!root3.cut(r3))return false;
    }
    gcor=gcor+u*j*Ecorr[i+1]+quad(q[i],j,z.Q,u,Hnew,Hc);
    cor=(1-u)*Ecorr[i+1]+gj*corr;
    if(!Ecorr[i].cut(cor))return false;
    cor=Ecorr[i];
   }else{
    I omega=I((.5+beta/(6*(1+beta))).l,(.5+beta/6).h);
    I ff=(1+z.Q)/hull(q[i],j)-1;
    I corr=(1+z.Q)*omega-z.Q+q[i]*M2[i+1]/(q[i]+u*s)+wt*(ff-Hc)*q[i]*j;
    cor=(1-u)*cor+corr*sq(u)/(q[i]*j);
   }
   if(!H[i].cut(Hnew+cor))return false;
   Hc=Hnew;
   // t-moment via conservation or push-forward
   I e=(1-u)*E[i+1]+u*H[i+1]+u*s*W[i];
   if(!E[i].cut(e)||!E[i].cut(y[i]-q[i]*H[i]))return false;
   I new2=sq(1-u)*M2[i+1]+2*u*(1-u)*E[i+1]+sq(u)*H[i+1]+sq(u*s)*W[i];
   if(!M2[i].cut(new2)||!M2[i].high(((1-P[n]/P[i])*E[i]).h))return false;
   if(H[i].h>0&&!M2[i].low((sq(E[i])/H[i].h).l))return false;
   if(extra){
    I m3=cube(1-u)*M3[i+1]+3*u*sq(1-u)*M2[i+1]+3*sq(u)*(1-u)*E[i+1]+cube(u)*H[i+1]+cube(u*s)*W[i];
    if(!M3[i].cut(m3)||!M3[i].high(((1-P[n]/P[i])*M2[i]).h))return false;
    if(E[i].h>1.e-100&&!M3[i].low((sq(M2[i])/E[i].h).l))return false;
   }
  }
  if(extra&&!Gcorr.cut(gcor))return false;
  return z.h.cut(1+H[0]);
 }
 bool prefix(){
  I K=z.K,disc=0;
  if(!R[0].cut(z.d))return false;
  for(int i=0;i<n;i++){
   I u=a[i],Z=q[i+1],z0=q[i];
   I Ra=R[i]-u*(z0+u*.5)*D[i];
   if(!Ra.low(0))return false;
   if(!R[i+1].cut((1-u)*Ra+u*Z*K))return false;
   if(!R[i+1].high((K*Z).h))return false;
   I pp=p[i+1]; I em=expI(-pp);
   auto t0=[](double x){return I(x)-1+expI(-I(x));};
   I rc=em*z.d+K*(z.r*(1-em)+I(t0(pp.l).l,t0(pp.h).h));
   disc=(1-u)*disc+K*sq(u)-(1-u)*u*(z0+u*.5)*D[i];
   if(!R[i+1].cut(rc-(z.d+K*(1-z.r))*em*(1-expI(-extras[i+1]))+disc))return false;
   I wt=I((.5-u/6).l,(.5-u/6+sq(u)/24).h);
   I corr=K-(z.d+K*(1-z.r))*expI(-p[i])*wt;
   if(!rcorr[i+1].cut((1-u)*rcorr[i]+sq(u)*corr-(1-u)*u*(z0+.5*u)*D[i]))return false;
   if(!R[i+1].cut(rc+rcorr[i+1]))return false;
   I g=inv(X[i]*(1+X[i]));
   I B=avgD[i]+g*R[i]-u*(1-u*.5+sq(u)*.5/Z)*D[i];
   if(!avgD[i+1].cut(B))return false;
   I rem=corrL[i]+sq(u)/Z*(corr+(1+Z)*D[i]*.5)-(1+z0)*rcorr[i]/(Z*X[i])-g*R[i];
   if(!corrL[i+1].cut(rem))return false;
   // D on reachable nonroot range, then whole [0,1].
   for(int wh=0;wh<2;wh++){
    I s=wh?I(0,1):I((P[n]/P[i+1]).l,1);
    I x=u*s,rho=z0+x; if(!rho.cut(I(z0.l,Z.h)))return false;
    I U=R[i]-x*(z0+x*.5)*D[i];if(!U.low(0))return false;
    auto&v=wh?Db:D;
    I bet=u/z0; if(!bet.high(z.bet.h))return false;
    I den=1+bet*s;
    if(!v[i+1].cut(sq(1-u)*v[i]+2*sq(bet/den)*(1+bet*(1-s)/den)*U+sq(u)*bet*(1-s)*D[i]/den))return false;
   }
   if(!avgD[i+1].cut(Db[i+1]*.5))return false;
   if(!corrL[i+1].cut(rcorr[i+1]/Z-avgD[i+1]))return false;
   if(!avgD[i+1].cut(rcorr[i+1]/Z-corrL[i+1]))return false;
  }
  return true;
 }
 bool ends(){
  I r=z.r,A=z.A,h=z.h,C=z.C,d=z.d,Q=z.Q,u=a[0],v=a[n-1];
  I e=E[1], t=u*I((P[n]/P[1]).l,1)/r;
  I fac=1-(e/(1+e))*t*(2+t)/sq(1+t);
  if(!fac.low(0))return false;
  if(!z.K.cut(h*C*q[1]/((1+r)*(1-u)*(1+e))+(d/r)*(1+u/r)*fac))return false;
  if(!z.K.cut(((1+Q)*h*(C/(1-v)-1)+R[n-1]/q[n-1]-avgD[n-1])/(1+q[n-1])))return false;
  I Z=Q-v;
  if(Z.l>0){
   if(!z.h.cut((z.K-(z.K*v+R[n-1]/q[n-1]-avgD[n-1])/(1+Q))/(C/(1-v)-1)))return false;
  }
  I total=0;
  for(int i=0;i<n;i++){
   I l=(R[i]/q[i]-a[i]*D[i]*.5)/q[i+1];
   if(!l.low(0))return false;
   total=total+a[i]*y[i+1]*l;
  }
  if(!z.K.cut((C-total)/A+d/r))return false;
  return true;
 }
 bool drift(bool project){
  I K=z.K;
  for(int i=0;i<n-1;i++){
   I x=q[i],Z=q[i+1],u=a[i],v=a[i+1],U=R[i],J=D[i];
   I L=(U/x-u*J*.5)/Z;if(!L.low(0))return false;
   Pair pair{x,Z,u,v,U,J,K,z.h*z.C,H[i+2],E[i+2],M2[i+2]};
   double tu=(1-P[n]/P[i+2]).h; if(tu<0||!pair.moment(b[i],c[i],I(0,tu)))return false;
   if(project&&!project_pair(pair,c[i],M3[i+2],I(0,tu),inv(X[i]),inv(X[i+1])))return false;
  }
  return true;
 }
 bool newton(){
  endbox::Point pt{z.r,z.A,z.K,z.u,z.v,z.x,Ecorr[0],Gcorr,rcorr[n-1],avgD[n-1],root2,root3};
  pt[8]=0;pt[9]=-corrL[n-1];
  if(!endbox::contract(pt))return false;
  z.r=pt[0];z.A=pt[1];z.K=pt[2];z.u=pt[3];z.v=pt[4];z.x=pt[5];
  Ecorr[0]=pt[6];Gcorr=pt[7];corrL[n-1]=-pt[9];root2=pt[10];root3=pt[11];
  return true;
 }
 bool step(bool project){
  return shape()&&tighten()&&z.band(n,true,false)&&suffix()&&prefix()&&ends()&&newton()&&drift(project);
 }
};
