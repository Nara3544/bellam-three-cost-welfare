#pragma once
#include "filter.hpp"
namespace cert {
// A pointwise enclosure c + d t + e t^2 for t in [0,tt].
struct Poly {
 I c,d,e;
 inline static thread_local I support=0;
 Poly(I c=0,I d=0,I e=0):c(c),d(d),e(e){}
 Poly(double c):c(c){}
 I range()const{return c+support*(d+support*e);}
 I mass(I m,I t,I tt)const{return c*m+d*t+e*tt;}
};
inline Poly operator-(Poly a){return {-a.c,-a.d,-a.e};}
inline Poly operator+(Poly a,Poly b){return {a.c+b.c,a.d+b.d,a.e+b.e};}
inline Poly operator-(Poly a,Poly b){return a+(-b);}
inline Poly operator*(Poly a,Poly b){
 return {a.c*b.c,a.c*b.d+a.d*b.c,
   a.c*b.e+a.d*b.d+a.e*b.c+Poly::support*(a.d*b.e+a.e*b.d+Poly::support*a.e*b.e)};
}
inline Poly operator/(Poly a,I b){return a*inv(b);}
inline Poly sq(Poly a){return a*a;}
struct KL{I K,L;};
struct Cell {
 I q,a,z,Q,C,h,d,k;
 I R,P; // R(0), bounds on P across all non-root arguments
 I H,M,V,T; // non-root mass, moments 1,2, bound on t
 void data(Mass mu) {
   T=I(0,max(0.,(Q-z).h));Poly::support=T;
   H=pos(mu.h-1);M=pos(Q-z*mu.h);V=mu.u;
   // always mu_i has non-root atoms at t=0 or small t
   M.h=min(M.h,(T*H).h);
   V.h=min(V.h,(T*M).h);
   if(H.l>0)V.l=max(V.l,(sq(M)/H).l);
   require(!H.empty()&&!M.empty()&&!V.empty(),"bad mass");
 }
 // mu K,L separate the root, exact in terms of interval-valued curvature averages
 KL kl()const {
    Poly t(0,1),s(1,-1),v=a*s;
    I u=cut(z-a*T,q+a*(1-T));
    Poly g(1, a/z, sq(a)/(z*u)); // z/(z-a t)
    Poly g2(1,2*a/z,sq(a)*(3-2*a*T/z)/sq(u));
    Poly rv=R-(q*v+.5*sq(v))*P;
    Poly kap=k*s+rv*(sq(t)*g-s*(z+t)*g2)/sq(z)+s*t*P-sq(t)*t*(a*P/(2*z));
    Poly lam=rv*(sq(s)*z+t*(1-2*t+(a/z)*sq(t)))*g2/(q*sq(z))-k*s*t*g/z
        +sq(s)*(a*s+t*g)*(P/(2*q))-sq(t)*t*(P/(2*z));
    I rootK=R/(q*z)-a*P/(2*z);
    I rootL=-R/(sq(q)*z)-P/(2*z);
    return {rootK+kap.mass(H,M,V),rootL+lam.mass(H,M,V)};
 }
};
}
