#pragma once
#include "collective.hpp"
namespace cert {
// Define nu^o_i the adjoint with terminal delta_0.
// d_i^o=nu^o_i 1 - Q/S h_i.  Moments v_i^o.  Endpoint
// S-U_m(1)=0 implies (1-U_m(0)/Q)=(d d_0^o+K sum a z d_i^o)/Q.
struct Contrast {
 I d0,V0,diff;
 static I dy(I V,I M,I alpha,I T){
    // m2 /(1-alpha t)
    I m3=V*T;
    if(M.l>0)m3.l=max(m3.l,(sq(V)/M).l);
    return V+alpha*m3/(1-alpha*T);
 }
 template<class T>
 bool get(const T &b){
    I r=b.r,Q=b.Q,S=b.S,k=b.k,d=b.d,A=b.A;
    I h0=1,vo=0,mo=0,de=inv(S);
    // Eliminate homogeneous terms against W separately.
    I tail=0,cw=0;
    int n=b.m;
    std::vector<I> W(n+1);
    W[0]=d;
    for(int i=0;i<n;i++){
      I x=b.q[i],a=b.a[i],z=b.q[i+1];
      I bc=(d+k*(1-r))*expi(r-x);
      I f=I((.5-a/6).l,(.5-a/6+sq(a)/24).h);
      cw=(1-a)*cw+sq(a)*(k-bc*f);
      W[i+1]=cut((1-a)*W[i]+k*a*z,b.baseline(z)+cw);
      if(W[i+1].empty())return false;
    }
    diff=W[n]/S;
    I surv=1;
    for(int i=n-1;i>=0;i--){
      I x=b.q[i],a=b.a[i],z=b.q[i+1],alpha=pos(cut(a/z,1-x/z)),u=b.maxsup(z);
      I vh=dy(b.V[i+1],b.M[i+1],alpha,u);
      I v0=dy(vo,mo,alpha,u);
      I ec=sq(alpha)*(v0-Q/S*vh)-(Q/S)*(a/x)*alpha;
      diff+=W[i]*ec;
      I hv=h0;
      I K=pos(mo-2*vo+u*vo)/(1-alpha*u);
      if(mo.l>0)K.l=max(K.l,(sq(pos(mo-vo))/mo).l);
      vo=sq(a)*hv+2*a*(1-a)*mo+sq(1-a)*vo+sq(a)*alpha*K;
      surv*=1-a;
      tail+=xdef(a);
      surv=cut(surv,expi(x-Q-I(0,min(tail.h,b.X.h))));
      // See below: intersect with exact branch support by direct product.
      de=(1-a)*de+ec;
      h0=cut(de+Q/S*b.hh[i],(1-a)*h0+Q*alpha+sq(alpha)*v0);
      mo=pos(cut(Q-x*h0,Q/S*(1+b.M[i])-x*de));
      if(h0.empty()||vo.empty()||mo.empty())return false;
      I mt=b.maxsup(x);
      vo.h=min(vo.h,(mt*mo).h);
      vo.l=max(vo.l,(sq(mo)/h0).l);
      // The atom on the first branch has mass one.
      I y=pos(1-surv);
      vo.l=max(vo.l,sq(y).l);
      mo.l=max(mo.l,y.l);
      vo.h=min(vo.h,(sq(y)+mt*pos(mo-y)).h);
      if(vo.empty()||mo.empty())return false;
    }
    diff=diff/Q;d0=de;V0=vo;
    return true;
 }
};
}
