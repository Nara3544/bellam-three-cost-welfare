// High-accuracy global enclosures. See VALUES.md before interpreting output.
#include "traverse.hpp"
#include "width.hpp"
#include "fixed.hpp"
#include "propose.hpp"
#include <memory>
#include <climits>

struct Outer {
 std::unique_ptr<Cover> c;
 std::unique_ptr<Bound> b;
 void tail(){
  if(c)return;
  c=std::make_unique<Cover>(192,2048);
  auto &z=c->out;Bound basic(192,z.r,z.A);
  b=std::make_unique<Bound>(profile(basic,z.K,224,8,*c));
 }
 void contains(const Guess&v,I K){
  int n=(int)v.size()-1;
  I r=v[0],S=0;
  Vec p(n+1),y(n+1);p[0]=0;y[n]=0;
  for(int i=1;i<=n;i++){
   need(v[i]>0&&(i==1||v[i]>v[i-1]),"trial order");
   p[i]=p[i-1]+v[i];y[n-i]=y[n-i+1]+v[n-i+1];S=S+sq(v[i]);
  }
  I A=p[n];
  need(r.l>=.0625&&(10*r).h<=1&&A.l>.49&&A.h<.59&&(r+A).h<.7&&
       (10*I(v[n])).h<=1&&K.l>=4&&K.h<=4.55,"series domain");
  if(n<192){
   double target=n<12?.00014:n<32?.00029:n<80?.0006:.00095;
   Traverse t(n,target);t.run();const Mesh &z=t.out;
   need(z.z.r.has(r)&&z.z.A.has(A)&&z.z.K.has(K),"finite outer");
   for(int i=0;i<=n;i++){
    if(i)need(z.a[i-1].has(v[i]),"finite width");
    need(z.p[i].has(p[i])&&z.y[i].has(y[i])&&z.q[i].has(r+p[i]),"finite segment");
   }
   return;
  }
  tail();
  need(b->r.has(r)&&b->A.has(A)&&c->out.K.has(K),"tail outer");
  need(S.h<=(b->sek.h*A).l,"tail squares");
  for(size_t j=0;j<c->lines.size();j++)
   need(c->lines[j].has(A-Cover::M[j]*r),"tail strip");
  for(int j=0;j<n;j++){
   I a=v[j+1],q=r+p[j];
   need(a.h<=b->amax.h&&a.h<=(b->bet.h*q).l&&
        a.h<=((A+b->c*p[j])/(b->N-b->L)).l,"tail width");
   for(auto [g,h]:b->lines)need(a.h<=((g+h*p[j])/b->N).l,"tail slope");
  }
 }
};

int degree(const Guess&z){
 I q=z[0];double b=0;
 for(size_t j=1;j<z.size();j++){
  q=q+z[j];b=max(b,(I(z[j])/q).h);
 }
 I theta=I(b)+0x1p-14;
 need(theta.h<.45,"series theta");
 int d=2;
 while(d<=128&&powi(theta,d).h>0x1p-106)++d;
 need(d<=128,"series degree");
 return d;
}

struct Value{
 int n,d;
 Dyad K,odds,gamma,grad,tiny;
 double loc;
 Value(int m,Outer&out,Guess* coordinates=nullptr):n(m){
  Trial t(n);t.solve();
  need(t.z.size()==size_t(n+1)&&t.K>4&&t.K<4.55&&t.G>.4&&t.G<.8,"trial");
  d=degree(t.z);
  Polys<Dyad> p(n,d);
  for(int j=0;j<=n;j++)p.z[j]=Dyad::exact(t.z[j]);
  p.prepare();
  K=Dyad::exact(t.K);p.forward(K);
  K=(K+p.T/Dyad::exact(t.G)).mid();
  out.contains(t.z,K.wide());
  p.forward(K);p.backward(K);
  Dyad T=p.T+Dyad(-4,4);  // 2^-94
  Dyad inv=Dyad(1)/(1+p.Q);
  // Each gradient component has truncation error <= 2^-74.
  Dyad w=Dyad::point(Dyad::Int(1)<<22);
  Dyad c=0;
  for(int j=1;j<=n;j++)c=c+p.grad[j];
  c=Dyad::point(c.mid().l/n);
  Dyad E=0;
  for(int j=0;j<=n;j++){
   Dyad u=((p.grad[j]+w.sym()-T*inv)-c)*inv;
   E=E+u*u;
  }
  Dyad v=c*inv;E=E+v*v;
  grad=Dyad(0,E.h);
  tiny=Dyad(0,T.mag());
  Dyad lower=K-8*(tiny+2*grad),upper=K+3*tiny;
  odds=Dyad(lower.l,upper.h);
  gamma=1-Dyad(1)/(1+odds);
  loc=(6*root(grad.wide())+root(24*tiny.wide())).h;
  if(coordinates)*coordinates=t.z;
 }
 void print()const{
  std::printf("PASS k=%d m=%d deg=%d grad2=%.7g T=%.7g radius=%.7g K=[%s,%s] gamma=[%s,%s]\n",
    n+1,n,d,up(grad.wide().h),up(tiny.wide().h),loc,odds.number(false).c_str(),odds.number(true).c_str(),
    gamma.number(false).c_str(),gamma.number(true).c_str());
  std::fflush(stdout);
 }
};

#ifndef VALUES_LIBRARY
int main(int argc,char**argv){
 envcheck();
 int a=argc>1?std::atoi(argv[1]):7,b=argc>2?std::atoi(argv[2]):a;
 need(7<=a&&a<=b&&b<=1000000,"value range");
 Outer out;
 for(int m=a;m<=b;m++){Value z(m,out);z.print();}
 std::printf("PASS values k=%d..%d count=%d\n",a+1,b+1,b-a+1);
}
#endif
