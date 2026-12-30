#pragma once
#include "gates.hpp"
#include "cell.hpp"
struct Box {
 I r,A,Q,K,C,d,x,h,Ch,ell,P,M0,dr,de,Tr,Te,rr,re,ee,Rm,Dm,zm;
 void init(I r_,I A_,I K_,I x_,I h_){
  K=K_;x=x_;h=h_;r=r_;A=A_;Q=r+A; P=expI(-A-x);C=(1+r)/P;
  auto d0=[](I r,I A,I x){return (1+r)*(expI(A+x)-1)-A;};
  d=I(d0(r.l,A.l,x.l).l,d0(r.h,A.h,x.h).h);
  Ch=C*h; ell=1+Q-r*h;
  M0=K-d/r; I v=r/(1+r);
  dr=-C*v-r*M0;de=C-1;
  Tr=-Ch*v-ell*C/r;Te=Ch;
  rr=Ch*(sq(v)-inv(sq(1+r)))+ell*(d/sq(r)+2*C/(1+r))-(h-ell)*M0;
  re=-Ch*v-ell*(C-1)/r+P*dr/(Q*(1+Q));
 }
 void terminal(I R,I D){
  Rm=R;Dm=D;zm=(R/Q-D*.5)/(1+Q);
  ee=Ch+2*(K-zm)/(1+Q)-R/sq(Q)+2*P*de/(Q*(1+Q));
 }
};
struct Bound {
 int N;
 std::vector<std::pair<double,double>> lines;
 I A,r,Q,L,c,amax,bet,sek;
 Bound(int n,I r_,I A_):N(n),A(A_),r(r_){
  Q=r+A;L=logI(1+A/r);
  I ratio=I(A.h)/r.l;
  c=(1+I(1)/ratio)*logI(1+ratio)-1;
  amax=I(0,(Q*L/N).h); bet=I(0,(A/r/N).h);
  sek=I(0,((r+Q)*L/(2*N)).h);  need(L.h<N&&Q.h<1&&bet.h<.5&&amax.h<.1,"uniform domain");
 }
 I step(I q,I r,I A) const {
  double h=( (A+c*(q-r))/(N-L) ).h;
  for(auto [b,m]:lines)h=min(h,((b+m*(q-r))/N).h);
  return I(0,min({amax.h,h,(q*bet).h}));
 }
};
struct Square {
 I e,g,h;
 bool ok() const {return e.l>0&&h.l>0&&(e*h-sq(g)).l>0;}
 I dual(I c,I d)const{
  I v1=sq(c)/e+sq(d-c*g/e)/(h-sq(g)/e);
  I v2=sq(d)/h+sq(c-d*g/h)/(e-sq(g)/h);
  return nonneg(cap(v1,v2));
 }
};
struct Piece {
 I q,a;
 Cell c;
 int end;
};
struct Slab {
 I q,a;
 int end;
 I m2,D,D1,D2,U;
 std::vector<Piece> pieces;
};
struct Grid:Box {
 Bound bd;
 int count,verbose;
 std::vector<double> g,T;
 std::vector<Slab> s;
 Vec slope,ts;
 Grid(Bound b,I r_,I A_,I K_,int div,int v):bd(b),verbose(v){
  I a=bd.amax;
  I X=I(0,(bd.A*bd.sek*(.5+a/(3*(1-a)))).h);
  I h0=1+hbound(r_,A_,r_+A_,X,I(0,(bd.A*bd.sek/A_).h),bd.bet);
  init(r_,A_,K_,X,h0);
  g.push_back(r.l);
  while(g.back()<Q.h)g.push_back(min(Q.h,g.back()*(1+1./div)));
  count=(int)g.size()-1;
  s.resize(count); T.resize(count+1);slope.resize(count);ts.resize(count);
  for(int j=0;j<count;j++){
   auto &o=s[j];o.q={g[j],g[j+1]};o.a=bd.step(o.q,r,A);o.end=endcell((o.q+o.a).h);
  }
 }
 int endcell(double z)const {return min(count-1,int(std::upper_bound(g.begin(),g.end(),z)-g.begin())-1);}
 I after(I q,I a)const{return cap(q+a,I(r.l,Q.h));}
 I width(int j)const{return I(g[j+1])-g[j];}
 I tau(I q)const{return cap(1-expI(-pospart(Q-q)-x),I(0,1));}
 std::pair<I,I> hm(I q)const{
  I y=pospart(Q-q),h=hbound(q,y,Q,x,bd.amax,bd.bet);
  return {h,pospart(y-q*h)};
 }
 void second(){
  I z=0;
  for(int i=count-1;i>=0;i--){
   auto &o=s[i];
   I b=o.q,u=bd.step(I(g[i],g[i+1]),r,A);
   auto [n,e]=hm(after(b,u));
   I der=2*(1-u)*e+u*n+sq(u)*e/b;

   I f=2*(1-u)*e+u*(I(0,(tau(b)*e).h)+n)+sq(u)*I(0,(e/b).h)+2*u*I(0,der.h);
   I w=expI(-2*width(i));
   I prev=w*z+(1-w)*.5*f;
   if(g[i+1]>=Q.l)prev.l=0;
   o.m2=nonneg(hull(z,prev));
   z=nonneg(prev);
  }
 }
 Measure measure(int i,I end,int k)const{
  auto [n,e]=hm(end);I tau0=tau(end);
  I v=s[i].m2;
  for(int j=i+1;j<=k;j++)v=hull(v,s[j].m2);
  need(v.high((tau0*e).h),"T2 high");
  if(n.h>0)need(v.low((sq(e)/n.h).l),"T2 low");
  I w=I(0,(tau0*v).h);
  if(e.h>0)need(w.low((sq(v)/e.h).l),"T3 low");
  return {n,e,v,w,tau0.h};
 }
 I rbound(I q,I D)const{
  I p=cap(q-r,I(0,A.h)); I em=expI(-p);
  auto aux=[](double x){return I(x)-1+expI(-I(x));};
  I rc=d*em+K*(r*(1-em)+I(aux(p.l).l,aux(p.h).h));
  return rc+I(-(D*p*(q+r)*.5).h,(K*p*bd.amax).h);
 }
 void prefix(){
  I Dtest(0,.25),D1test(0,.5);
  need((K-.5*(d+K*(1-r))).l>0,"discretization sign");
  std::vector<std::array<double,3>> rates(count);
  std::array<I,3> sums{};
  I Rf;
  for(int i=0;i<count;i++){
   auto&o=s[i];I q=o.q,a=o.a;
   I R=rbound(q,Dtest),Z=q+a;
   need((R-Dtest*a*Z).l>0&&a.h<1&&(a*(1+bd.bet)).h<2,"positive states");
   I f0=2*a*Z*R/cube(q);
   I f1=sq(a)*Z*(3*Dtest/sq(q)+6*R/powi(q,4));
   I f2=cube(a)*Z*(4*D1test/sq(q)+12*Dtest/cube(q)+24*R/powi(q,5));
   for(int k=i;k<=o.end;k++){
    int l=0;for(auto z:{f0,f1,f2}){rates[k][l]=max(rates[k][l],z.h);l++;}
   }
   for(int l=0;l<3;l++)sums[l]=sums[l]+width(i)*rates[i][l];
   o.D=I(0,sums[0].h);o.D1=ball(sums[1].h);o.D2=ball(sums[2].h);
   o.U=rbound(q,o.D);
  }
  need(sums[0].h<Dtest.h&&sums[1].h<D1test.h,"derivative bootstrap");
  terminal(rbound(Q,s.back().D),s.back().D);
  if(verbose>=2){for(I z:{r,A,x,Ch,d,h,sums[0],sums[1],sums[2],rr,re,ee})z.print();puts("");}
 }
 void compute(int pieces,int parts){
  second();prefix();
  for(int j=0;j<count;j++){
   auto&o=s[j];I q=o.q,a=o.a;
   for(int k=0;k<pieces;k++){
    I w=cap(a,I((a*0+I(a.h)*k/pieces).l,(I(a.h)*(k+1)/pieces).h));
    if((q+w).l>Q.h)continue;
    I b=after(q,w); int end=endcell(b.h); Measure l=measure(j,b,end);
    for(int u=0;u<parts;u++){
     I U=o.U; if(parts==2)U=u?U.h:U.l;
     auto v=local({q,w,K,U,o.D,o.D1,o.D2},l);
     v.e=v.e+Ch/sq(1-w);
     o.pieces.push_back({q,w,v,end});
    }
   }
  }
 }
 bool theta(double margin){
  T[0]=0;double prev=0;
  std::vector<double> maxs(count,1e100);
  for(int j=0;j<count;j++){
   auto&o=s[j];
   for(auto &p:o.pieces){
    auto &c=p.c;
    if(c.e.l<=0||c.h.l<=0)return false;
    I A=hull(T[j],min(0.,T[j]+prev*p.a.h));
    double G=(c.g-o.q*A).mag();
    double val=(c.h.l*(1-margin)-G*G/(c.e.l*(1-margin)))/o.q.mid()/o.q.mid();
    val-=.05*std::abs(val)+.03;
    for(int k=j;k<=p.end;k++)maxs[k]=min(maxs[k],val);
   }
   prev=std::max(maxs[j],-1e8);
   T[j+1]=std::clamp(T[j]+prev*(g[j+1]-g[j]),-20000.,0.);
   need(std::isfinite(T[j+1])&&T[j+1]<=0,"spline sign");
   ts[j]=hull(T[j],T[j+1]);slope[j]=(I(T[j+1])-T[j])/width(j);
  }
  return true;
 }
 Square matrix(int j,const Piece&p)const{
  I th=ts[j],sl=slope[j];
  for(int k=j+1;k<=p.end;k++){th=hull(th,ts[k]);sl=hull(sl,slope[k]);}
  auto &c=p.c;
  return {c.e-p.a*th,c.g-p.q*th,c.h-sq(p.q)*sl};
 }
};
