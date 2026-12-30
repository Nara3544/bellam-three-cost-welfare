#pragma once
#include "energy.hpp"
namespace sweep {
// Acyclic enclosure of paths of arbitrary length, for p away from zero.
// Each path starts at 0 and ends at 1 in the coordinate (q-r)/A.
struct Edge{
 int k;
 I left,right,w,a;
 Slice led;
};
struct State {
 I t,u;
 bool usable=true,reached=false,complete=false;
 std::vector<Edge> arcs;
 struct Front{
    I deviation,d,d1,d2;
 }cost,unit;
 struct Rear{
    I xi,T;
 }full,zero;
 I tau;
};
struct Paths {
 Corridor &c;
 int n;
 std::vector<State> v;
 int count=0;
 bool possible=false;
 Paths(Corridor&g):c(g),n(g.n+1),v(n+1){}
 bool arcs(){
   if(c.p.l<=0)return false;
   v[0].t=0;v[0].u=c.c.U;v[0].reached=true;
   v[n].t=1;v[n].complete=true;
   I inside=I((c.p*c.c.U/c.A).l,(1-c.p*c.c.V/c.A).h);
   for(int j=1;j<n;j++){
     auto &s=v[j];
     s.t=c.cell[j-1].t;
     if(!s.t.cut(inside)){s.usable=false;continue;}
     s.u=c.cell[j-1].u;
     if((c.p*s.u/c.A).l<=s.t.wid())return false;
   }
   for(int j=0;j<n;j++){
     auto &s=v[j];if(!s.reached)continue;
     I y=s.t+c.p*s.u/c.A;
     for(int k=j+1;k<=n;k++){
       State &b=v[k];
       if(!b.usable||!y.meets(b.t))continue;
       I l=s.t,r=b.t,w=s.u;
       if(k==n&&!w.cut(c.c.V))continue;
       if(k<n&&!w.high(b.u.h))continue;
       if(j>0&&!w.low(c.c.U.l))continue;
       I a=w*c.p;
       bool good=true;
       for(int p=0;p<3;p++){
          I len=a/c.A;
          if(!r.cut(l+len)||!l.cut(r-len)||!a.cut(c.A*(r-l))||
             !w.cut(a/c.p)||!w.cut(c.c.limit(c.r+c.A*l,c.A*l))||
             !a.cut(w*c.p)){good=false;break;}
       }
       if(!good)continue;
       b.reached=true;
       s.arcs.push_back({k,l,r,w,a,{}});
     }
   }
   if(!v[n].reached)return true;
   for(int j=n-1;j>=0;j--){
     auto&s=v[j];
     for(auto &e:s.arcs)if(v[e.k].complete){
       s.complete=true;count++;
     }
   }
   possible=v[0].complete;
   return true;
 }
 static void put(I&x,I y,bool old){x=old?hull(x,y):y;}
 I q(I t)const{return c.r+c.A*t;}
 I mass(I z,I y,bool full)const{return full?1+hc(z,c.Q):(c.Q*(1+hc(z,c.Q))+expI(-y))/(1+c.Q);}
 Measure law(const State&s,I z,I y,bool full){
   auto &b=full?s.full:s.zero;
   I h0=mass(z,y,full);
   I h=pos(h0+b.xi-(full?1:0)),M=pos(y-z*(h-(full?0:1)));
   M.high(y.h);
   I tau=s.tau;tau.high(min(y.h,c.tau(y).h));
   I T=b.T;
   T.high((tau*M).h);
   if(h.h>1.e-120)T.low((sq(M)/h.h).l);
   if(!full){
      I L=pos(h-1);
      I w=sq(tau);
      if(L.h>1.e-120)w=w+sq(pos(M-tau))/L.h;
      T.low(w.l);
   }
   I F(0,(tau*T).h);
   if(M.h>1.e-120)F.low((sq(T)/M.h).l);
   return {h,M,T,F,tau.h};
 }
 void suffix(){
   for(int j=n-1;j>=0;j--){
     auto&s=v[j];bool old=false;
     for(auto&e:s.arcs){
       State&b=v[e.k];
       if(!b.complete)continue;
       I x=q(e.left),Z=q(e.right),y=pos(c.A*(1-e.right)),a=e.a;
       I del=a/Z;del.high((I(a.h)/(I(a.h)+x.l)).h);
       I wt=I(.5)-a/6+I(0,sq(a).h)/24;
       I wt1=I(1)/6-a/24+I(0,sq(a).h)/120;
       I jb=(I(1)/6+del/12+sq(del)*join(I(1)/20,I(1)/(20*(1-del))))/Z;
       I tau=a+(1-a)*b.tau;
       tau.high(min((c.A*(1-e.left)).h,c.tau(c.A*(1-e.left)).h));
       put(s.tau,tau,old);
       for(bool full:{false,true}){
         auto&m=full?s.full:s.zero;auto&r=full?b.full:b.zero;
         I h=mass(Z,y,full),B=full?1+c.Q:c.Q,ec=B-Z*h;
         auto v=law(b,Z,y,full);
         I t=v.t2+del*v.t3/I((1-del*v.tau).l,1);
         I loc=(full?1:0)-B*.5+B*a*jb+(1-del)*t+hull(x,Z)*(wt*ec+wt1*a*h);
         I xi=(1-a)*r.xi+sq(a)*loc/(x*Z);
         if(full)xi=pos(xi);
         I T=sq(1-a)*v.t2+2*a*(1-a)*v.m+sq(a)*v.h+cube(a)*I(0,(v.m/Z).h);
         put(m.xi,xi,old);put(m.T,T,old);
       }
       old=true;
     }
   }
   c.h.cut(mass(c.r,c.A,true)+v[0].full.xi);
   c.hzero.cut((mass(c.r,c.A,false)+v[0].zero.xi)/c.Q);
   c.Ch=c.C*c.h;
 }
 Frame::Field get(int j,I t,bool one){
   State&s=v[j];const auto &p=one?s.unit:s.cost;
   I R=c.rc(c.A*t,one)+p.deviation,D=p.d;
   if(j>0&&j<n){
    const auto &f=one?c.cell[j-1].unit:c.cell[j-1].cost;
    R.cut(f.R);D.cut(f.D);
   }
   return {R,D,0};
 }
 void prefix(){
   std::vector<bool> used(n+1,false);
   for(int j=0;j<n;j++){
     auto &s=v[j];
     if(!s.complete)continue;
     for(auto&e:s.arcs){
       auto&b=v[e.k];if(!b.complete)continue;
       I a=e.a,x=q(e.left),Z=q(e.right),P=c.A*e.left;
       I sig=1-b.tau,z=x+a*sig;
       I decay=sq(1-a)+cube(a)*b.tau/z;
       decay.high(expI(-2*a).h);
       I fac=2*sq(a)*join(x/Z,Column::rate(sig))/(x*Z);
       for(bool one:{false,true}){
         auto &f=one?s.unit:s.cost,&u=one?b.unit:b.cost;
         auto [R,D,h0]=get(j,e.left,one);
         I K=one?I(0):c.K,d=one?I(1):c.d;
         I g=K-(d+K*(1-c.r))*expI(-P)*(.5-a/6+I(0,sq(a).h)/24);
         I dev=(1-a)*(f.deviation-a*(x+a*.5)*D)+sq(a)*g;
         I du=I(sq(1-a).l,decay.h)*D+fac*pos(R-I(0,(a*(x+a*.5)*D).h));
         put(u.deviation,dev,used[e.k]);put(u.d,du,used[e.k]);
         if(!one){
            I du1=decay*f.d1+cube(a)*Z*(3*D/sq(z)+6*R/powi(z,4));
            I du2=decay*f.d2+powi(a,4)*Z*(4*f.d1/sq(z)+12*D/cube(z)+24*R/powi(z,5));
            put(u.d1,du1,used[e.k]);put(u.d2,du2,used[e.k]);
         }
       }
       used[e.k]=true;
     }
   }
   c.last[0].R.cut(get(n,1,false).R);
 }
 void build_all(){
   suffix();prefix();
   for(int j=0;j<n;j++)for(auto&e:v[j].arcs){
     auto&b=v[e.k];if(!b.complete)continue;
     I Z=q(e.right),y=pos(c.A*(1-e.right)),x=q(e.left);
     auto l=law(b,Z,y,true),h=law(b,Z,y,false);
     h.h=h.h/c.Q;h.m=h.m/c.Q;h.t2=h.t2/c.Q;h.t3=h.t3/c.Q;
     auto f=get(j,e.left,false);
     auto&p=v[j].cost;
     Model z{x,e.a,c.K,f.R,f.D,ball(p.d1.h),ball(p.d2.h)};
     e.led=build(j,e.k,z,l,h,get(j,e.left,true),e.w,c.Ch,y);
   }
 }
};
}
