#pragma once
#include "dual.hpp"
#include "uniform.hpp"
namespace moment_ad {
// Enclosures on the q-axis for two endpoint responses, the state and
// the row multipliers. No recurrence of primal derivatives is used.
inline constexpr double weight=6;
inline I normtail(const V&x){
 double p=0,b=1;
 for(int i=3;i<G;i++){p=max(p,(I(x[i].mag())/b).h);b*=weight;}
 return I(0,p);
}
struct Mult{
 I k,h,hi;
 I call(const V&y)const{
  return h*y[H]-k*y[G]+ball((hi*normtail(y)).h);
 }
};
struct Layer{
 I q,lambda,mu,dLambda,dMu;
};
struct States{
 Grid &g;
 std::vector<Layer> levels;
 I lambdaQ;
 static constexpr double tail=1.e-8;
 States(Grid& grid):g(grid),levels(g.count){
  I r=g.r,A=g.A,Q=g.Q,K=g.K,alpha=g.bd.amax,b=g.bd.bet;
  need(r.l>=.0625&&(10*r).h<1&&A.l>.48&&A.h<.6&&Q.h<.71&&K.l>=4&&K.h<4.56,"dual domain");
  need(alpha.h<.0042&&b.h<.034&&expI(-A-g.x).l>.52,"dual disk");
  need((1-b*weight).l>0,"weighted series");
  // Coefficients from moments of order >=2. Growth apart from new sources.
  I growth=expI(sq(alpha)*(1+weight)*(1+weight)*logI(1+A/r)/(weight*(1-b*weight)));
  g.second();
  I dl=0,dm=0;
  std::vector<I> vl(g.count),vm(g.count);
  // Up to the first violation of the two trial bounds.
  for(int j=0;j<g.count;j++){
   auto &o=g.s[j];
   auto l=bounds(o.q,I(0,.05),I(0,.13));
   I factor=o.a/(sq(o.q)*(1-b*weight));
   for(int k=j;k<=o.end;k++){
    vl[k].h=max(vl[k].h,(factor*l.lambda.mag()).h);
    vm[k].h=max(vm[k].h,(factor*l.mu.mag()).h);
   }
   dl=dl+g.width(j)*vl[j];dm=dm+g.width(j)*vm[j];
   levels[j]=bounds(o.q,nonneg(growth*dl),nonneg(growth*dm));
  }
  need(levels.back().dLambda.h<.05&&levels.back().dMu.h<.13,"dual bootstrap");
  lambdaQ=bounds(g.Q,levels.back().dLambda,levels.back().dMu).lambda;
 }
 Layer bounds(I q,I dl,I dm)const{
  I p=cap(q-g.r,I(0,g.A.h)),alpha=g.bd.amax;
  I err=p*(q+g.r+alpha),em=expI(-p);
  auto f=[](I p){return p+expI(-p)-1;};
  I v(f(p.l).l,f(p.h).h);
  I uc=g.d*em+g.K*(g.r*(1-em)+v);
  need((g.K-.5*(g.d+g.K*(1-g.r))).l>0,"comparison sign");
  I lambda=uc+ball((dl*err).h)+g.K*alpha*p;
  I mu=expI(-p-g.x)+ball((dm*err).h);
  return {q,lambda,mu,dl,dm};
 }
 I response(I z)const{
  I y=pospart(g.Q-z),alpha=g.bd.amax,delta=g.tau(z);
  I c=(1+hc(z,g.Q)+expI(-y)/g.Q)/(1+g.Q);
  I w=alpha*y/(z*g.Q);
  I neg=(w+y*alpha*c)*.5;
  I inc=.5*alpha*logI(1+y/z)+delta*w;
  return c+I(-neg.h,inc.h);
 }
 void moments(int j,I z,int k,V&y,V&W)const{
  auto nu=g.measure(j,z,k);
  y[0]=1;y[1]=g.Q;y[H]=nu.h;y[3]=nu.t2;
  I t(0,nu.tau);
  if(nu.m.h>0)need(t.low((nu.t2/nu.m.h).l),"moment ratio");
  W[1]=1;W[H]=response(z);
  I tau=g.tau(z),w=pospart(1-z*W[H]);
  W[3]=I((sq(w)/W[H]).l,(tau*w).h);
  // A support upper bound is not a lower bound on a moment ratio.
  I wt(0,tau.h);
  if(w.h>0)need(wt.low((W[3]/w.h).l),"endpoint response ratio");
  for(int l=4;l<G;l++){y[l]=y[l-1]*t;W[l]=W[l-1]*wt;}
  for(int l=H;l<G;l++){y[l]=y[l]+ball(tail);W[l]=W[l]+ball(tail);}
 }
};
}
