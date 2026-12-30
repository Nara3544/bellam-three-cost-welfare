#pragma once
#include "medium.hpp"
namespace cert {
struct Local {
 // quadratic coefficients and the bilinear terms
 I E,G,H,Kr,Lr;   // E,G,H with v=a eta/q incl. Ch
 I Kp,Lp;         // absolute effect of an arbitrary P with ||P||_inf <=1 on K and qL
 I rk,rl,dk,dl;   // coefficients of -R_K,-q R_L, K'(0),qL'(0)
 I pk,pl;         // enclosures of K''(t), qL''(t) on [0,T]
 I K,L;           // auxiliary gradients
};
struct J {
 Poly y,da,dq;
 J(Poly y=0,Poly da=0,Poly dq=0):y(y),da(da),dq(dq){}
 J(double y):y(y){}
 J(I y):y(y){}
};
inline J operator+(J x,J y){return {x.y+y.y,x.da+y.da,x.dq+y.dq};}
inline J operator-(J x,J y){return {x.y-y.y,x.da-y.da,x.dq-y.dq};}
inline J operator-(J x){return {-x.y,-x.da,-x.dq};}
inline J operator*(J x,J y){return {x.y*y.y,x.y*y.da+x.da*y.y,x.y*y.dq+x.dq*y.y};}
inline J operator/(J x,I a){return {x.y/a,x.da/a,x.dq/a};}
inline J sq(J x){return x*x;}
struct J2{
 I y,d,dd;
 J2(I y=0,I d=0,I dd=0):y(y),d(d),dd(dd){}
 J2(double y):y(y){}
};
inline J2 operator+(J2 x,J2 y){return {x.y+y.y,x.d+y.d,x.dd+y.dd};}
inline J2 operator-(J2 x,J2 y){return {x.y-y.y,x.d-y.d,x.dd-y.dd};}
inline J2 operator*(J2 x,J2 y){return {x.y*y.y,x.d*y.y+x.y*y.d,x.dd*y.y+2*x.d*y.d+x.y*y.dd};}
inline J2 operator/(J2 x,I a){return {x.y/a,x.d/a,x.dd/a};}
inline J2 sq(J2 x){return x*x;}
struct HCell: Cell {
 I P1;
 // t-derivatives at a point or subinterval. R is R(0).
 std::pair<J2,J2> derivs(I t0)const{
   I s0=1-t0,v0=a*s0,u=cut(q+v0,z-a*t0);
   I g=inv(u);
   J2 t(t0,1),s(s0,-1),v(v0,-a),iu(g,a*sq(g),2*sq(a)*g*sq(g));
   J2 rv(R-(q*v0+.5*sq(v0))*P,a*u*P,-sq(a)*(P+u*P1));
   J2 Ia(t0*P,P,((1-a)*(1-a)*P1-sq(a)*P1));
   J2 A(.5*sq(s0)*P,-s0*P,P+v0*P1);
   J2 B(.5*sq(t0)*P,t0*P,P-a*t0*P1);
   J2 jK=k*s+rv*(sq(t)*iu/z-s*(z+t)*sq(iu))+s*Ia-a*t*B/z;
   J2 jL=rv*(sq(s)*z+t*(1-2*t+(a/z)*sq(t)))*sq(iu)-q*k*s*t*iu+(v+t*z*iu)*A-q*t*B/z;
   return {jK,jL}; // K, qL
 }
 Local local(int pieces=2)const {
   Poly::support=T;
   Poly s0(1,-1),t0(0,1),v0=a*s0;I u=cut(z-a*T,q+a*(1-T));
   // derivatives da means a*D_a, dq means q*D_q
   J s(s0,a*s0,q*s0),t(t0,-a*s0,-q*s0),b(a,a),x(q,0,q),zz(z,a,q);
   J v=b*s;
   Poly g(1,a/z,sq(a)/(z*u)),g2(1,2*a/z,sq(a)*(3-2*a*T/z)/sq(u));
   Poly ua=(1+a)*v0,uq=q*(1+v0);
   J iu(g/z,-ua*g2/sq(z),-uq*g2/sq(z));
   J iz(inv(z),-a/sq(z),-q/sq(z)),ix(inv(q),0,-inv(q));
   J rv(R-(q*v0+.5*sq(v0))*P,-ua*(q+v0)*P,q*(q*k-R+q*v0*P-(q+v0)*P));
   J Ia(t0*P,a*(v0*P-(1+a)*s0*P),-q*(t0*P+P));
   J A(.5*sq(s0)*P,0,.5*q*sq(s0)*P1);
   J B(.5*sq(t0)*P,t0*P-t0*(1+a)*s0*P-sq(t0)*P,q*(-t0*P+.5*(1-a)*sq(t0)*P1));
   J cK=k*s+rv*(sq(t)*iu*iz-s*(zz+t)*sq(iu))+s*Ia-b*t*B*iz;
   J cL=rv*(sq(s)*zz+t*(1-2*t+b*iz*sq(t)))*sq(iu)*ix-k*s*t*iu+(v+t*zz*iu)*A*ix-t*B*iz;
   auto measure=[&](Poly e){return e.mass(H,M,V);};
   I k0=k-(R-a*(q+.5*a)*P)/z;
   I l0=R/(q*z)-a*P/(2*z);
   I k1=R/(q*z)-a*P/(2*z);
   I l1=-R/(sq(q)*z)-P/(2*z);
   I me=measure(cK.y+cK.da-(a*k0/z)*t0);
   I mg=measure(cK.dq-(q*k0/z)*t0);
   I mh=q*measure(cL.dq-(q*l0/z)*t0);
   // Evaluate root independently.
   I re=(R-a*(q+.5*a)*P)/sq(z)-a*k0/z;
   I dr=q*k-R-q*P;
   I dB=-P+.5*(1-a)*P1;
   I rg=(dr-R*(inv(q)+inv(z))-a*q*dB+a*q*P/(2*z)-q*k0)/z;
   I rh=(-dr+R*(2*inv(q)+inv(z))-sq(q)*dB+sq(q)*P/(2*z)-sq(q)*l0)/z;
   Local l;
   l.E=C*h/sq(1-a)+me+re;l.G=mg+rg;l.H=mh+rh;
   l.K=measure(cK.y)+k1;l.L=measure(cL.y)+l1;
   HCell aux=*this;aux.R=1;aux.k=aux.P=0;
   auto y=aux.kl();l.Kr=y.K;l.Lr=q*y.L;
   aux.R=0;aux.P=pm(1);y=aux.kl();l.Kp=y.K;l.Lp=q*y.L;
   auto [dk,dl]=derivs(0.);
   l.dk=dk.d;l.dl=dl.d;l.rk=k0-z*dk.d;l.rl=q*l0-z*dl.d;
   I pk(1.e9,-1.e9),pl=pk;
   for(int ii=0;ii<pieces;++ii){
    auto [ck,cl]=derivs(cut(T,I(ii,ii+1)*T.h/pieces));
    pk=hull(pk,ck.dd);pl=hull(pl,cl.dd);
   }
   l.pk=pk;l.pl=pl;
   return l;
 }
};
}
