#pragma once
#include "scaled.hpp"
namespace sweep {
// Exact continuous comparison for the second moment of the non-root mass.
inline I sei(I t){
 need(t.l>0&&t.h<2.1,"second moment integral");
 I b(-.01,0);
 for(int j=24;j>=1;j--)b=(-t/j)*(I(1)/j+b);
 return b;
}
inline I second_point(double q,double a){
 if(q>=a)return 0;
 I x(q),y(a);
 I U=expI(2*x)*(logI(y/x)+sei(2*y)-sei(2*x));
 I h=1+hcpoint(q,a);
 return 1+2*y+expI(2*(x-y))-2*(1+x)*h+2*(1+y)*U;
}
inline I second(I z,I Y,I Q,I hx,I alpha,I beta,I upperH){
 I T=join(second_point(z.h,Q.l),second_point(z.l,Q.h));
 I L=logI(1+Y/z),v=1+Q;
 I e=pos(Y-z*upperH),tau=pos(1-expI(-Y-hx));
 I F=(1-Q)*.5+v*beta/6+tau*e;
 I B=sq(Y)/Q,C=pos(Y*(z+Q)*.5-sq(z)*L);
 I mass=alpha*(1+beta)*(F*B+v*.5*(C+alpha*B));
 I integral=pos((z-1)*upperH+v*L-2*Y);
 integral.high((Y*e).h);
 I low=mass+sq(alpha)*(4*integral/3+2*(1+e)*(1+beta)*L/3);
 I upp=alpha*((1+beta)*integral+2*alpha*e/3);
 return pos(T+I(-low.h,upp.h));
}
inline bool root2(Window&w){
 auto [r,A,K,p,U,V,X,H,G,B,J2,J3]=w.get();
 I u=p*U,v=p*V,q=r+u,Q=r+A;
 if(Q.h>1||(A-u).l<=0)return true;
 I delta=u/q,Y=A-u,t=pos(1-expI(-Y-p*X));
 if((delta*t).h>=1)return true;
 I h1=hc(q,Q),h=hbound(q,Y,Q,p*X,v,u/r,u);
 I e=pos(Y-q*h);
 I T=second(q,Y,Q,p*X,v,u/r,h1);
 if(!T.high((t*e).h))return false;
 if(h.h>0&&!T.low((sq(e)/h.h).l))return false;
 I m3(0,(t*T).h);
 if(e.h>0&&!m3.low((sq(T)/e.h).l))return false;
 return w.J2.cut(T+delta*m3/I((1-delta*t).l,1))&&w.J3.cut(m3/I(sq(1-delta*t).l,1));
}
}
