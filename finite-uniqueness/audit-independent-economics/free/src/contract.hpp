#pragma once
#include "filter.hpp"
#include "precise.hpp"
namespace cert {
struct Shape{
 int m;
 I r,Q,S,A,C,d,X,B,k,h;
 std::vector<I> q,a,R,P,hh;
 Shape(int m):m(m),q(m+1),a(m),R(m+1),P(m+1),hh(m+1){}
 bool init(const ClockMetric& M,I k0){
    Domain &D=M.D;
    r=D.r;Q=D.Q;A=D.A;S=D.S;
    C=M.C;d=M.d;X=M.X;B=M.B;
    k=cut(k0,I((d/r).l,D.K.h));if(k.empty())return false;
    h=I(D.H.l,((k*D.U-D.S)/d).h);if(h.empty())return false;
    q[0]=r;q[m]=Q;
    for(int i=1;i<m;++i){
      q[i]=cut(M.node(i),I(r.l,(r+(Q-r)*(I(i)/m)).h));
      if(q[i].empty())return false;
    }
    for(int i=0;i<m;i++){
      I cap=M.powercap;
      I li=D.lam(q[i+1]);
      if(li.l>0)cap.h=min(cap.h,((M.I0*(1+root(pos(M.v*(m-1)))))/(m*root(li))).h);
      // order + quadratic budget
      I e=pos(B-sq(A)/m);
      cap.h=min(cap.h,(A/m+root(pos(e*i/(m*(m-i))))).h);
      cap.l=max(cap.l,(A/m-root(pos(e*(m-1-i)/(m*(i+1))))).l);
      a[i]=cap;if(cap.empty())return false;
    }
    hh[0]=h;hh[m]=1;
    return true;
 }
 bool order(){
   for(int rep=0;rep<2;rep++){
     for(int i=0;i<m;i++){
       if(i>0)a[i].l=max(a[i].l,a[i-1].l);
       a[i].h=min(a[i].h,((Q-q[i])/(m-i)).h);
       if(a[i].empty()||!narrow(q[i+1],q[i]+a[i]))return false;
     }
     for(int i=m-1;i>=0;i--){
       if(i<m-1)a[i].h=min(a[i].h,a[i+1].h);
       a[i].l=max(a[i].l,((q[i+1]-r)/(i+1)).l);
       if(a[i].empty()||!narrow(q[i],q[i+1]-a[i])||!narrow(a[i],q[i+1]-q[i]))return false;
     }
   }
   // sum of quadratic and logarithmic defects, projecting out the sum of the steps
   I ax=A/m, bbar=sq(A)/m, xbar=xdef(ax)*m, err=0;
   for(I t:a)err+=sq(t-ax);
   I b0=bbar+err;
   if(!narrow(B,b0)||!narrow(X,xbar+.5*err/sq(1-I(a.front().l,a.back().h))))return false;
   I cd=(1+r)*expi(A)*(expi(X)-1);
   I d0=I((expi(I(Q.l)-r.h)*(1+I(r.h))-1-Q.l).l,(expi(I(Q.h)-r.l)*(1+I(r.l))-1-Q.h).h);
   if(!narrow(d,d0+cd)||!narrow(C,S+d)||!narrow(k,I((d/r).l,inf)))return false;
   return true;
 }
};
}
