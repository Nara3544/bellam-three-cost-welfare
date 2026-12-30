// Local derivatives on a cell. Independent of the enclosing grid.
#pragma once
#include "interval.hpp"
struct Poly {
 // interval polynomial in t through power 3. The last coefficient includes the remainder.
 I c[4];
 inline static thread_local I tr{0,1};
 Poly()=default;
 Poly(double x):c{I(x),0,0,0}{}
 Poly(I x):c{x,0,0,0}{}
 Poly(I a,I b,I d,I e):c{a,b,d,e}{}
 I eval() const{return c[0]+tr*(c[1]+tr*(c[2]+tr*c[3]));}
};
inline Poly operator+(Poly a,Poly b){return {a.c[0]+b.c[0],a.c[1]+b.c[1],a.c[2]+b.c[2],a.c[3]+b.c[3]};}
inline Poly operator-(Poly a,Poly b){return {a.c[0]-b.c[0],a.c[1]-b.c[1],a.c[2]-b.c[2],a.c[3]-b.c[3]};}
inline Poly operator-(Poly a){return {-a.c[0],-a.c[1],-a.c[2],-a.c[3]};}
inline Poly operator*(const Poly&A,const Poly&B){
 const I *x=A.c,*y=B.c;
 I a=x[0]*y[0],b=x[1]*y[0]+x[0]*y[1],c=x[2]*y[0]+x[1]*y[1]+x[0]*y[2];
 I d=x[3]*y[0]+x[2]*y[1]+x[1]*y[2]+x[0]*y[3];
 I f=x[2]*y[3]+x[3]*y[2],g=x[3]*y[3],e=x[1]*y[3]+x[3]*y[1]+x[2]*y[2];
 return {a,b,c,d+Poly::tr*(e+Poly::tr*(f+Poly::tr*g))};
}
inline Poly operator*(I a,Poly b){return {a*b.c[0],a*b.c[1],a*b.c[2],a*b.c[3]};}
inline Poly operator*(Poly b,I a){return a*b;}
inline Poly operator*(double a,Poly b){return I(a)*b;}
inline Poly operator*(Poly b,double a){return I(a)*b;}
inline Poly operator+(I a,Poly b){b.c[0]=a+b.c[0];return b;}
inline Poly operator+(Poly b,I a){return a+b;}
inline Poly operator-(I a,Poly b){return a+(-b);}
inline Poly operator-(Poly b,I a){return (-a)+b;}
inline Poly invLinear(I q,I a,Poly){
 I invz=inv(q+a),beta=a*invz;
 return {invz,beta*invz,sq(beta)*invz,cube(beta)/(q+a*(1-Poly::tr))};
}
inline I invLinear(I q,I a,I t){return inv(q+a*(1-t));}
template<class T>struct Jet{
 T f,dt,dtt,da,dq;
 Jet():f(0),dt(0),dtt(0),da(0),dq(0){}
 Jet(T v):f(v),dt(0),dtt(0),da(0),dq(0){}
 Jet(T v,T b,T c,T d,T e):f(v),dt(b),dtt(c),da(d),dq(e){}
};
template<class T>inline Jet<T> operator+(const Jet<T>&x,const Jet<T>&y){return {x.f+y.f,x.dt+y.dt,x.dtt+y.dtt,x.da+y.da,x.dq+y.dq};}
template<class T>inline Jet<T> operator-(const Jet<T>&x,const Jet<T>&y){return {x.f-y.f,x.dt-y.dt,x.dtt-y.dtt,x.da-y.da,x.dq-y.dq};}
template<class T>inline Jet<T> operator*(const Jet<T>&x,const Jet<T>&y){
 return {x.f*y.f,x.dt*y.f+x.f*y.dt,x.dtt*y.f+x.f*y.dtt+2*x.dt*y.dt,x.da*y.f+x.f*y.da,x.dq*y.f+x.f*y.dq};
}
template<class T>inline Jet<T> operator*(const Jet<T>&x,I y){return {x.f*y,x.dt*y,x.dtt*y,x.da*y,x.dq*y};}
template<class T>inline Jet<T> operator*(I y,const Jet<T>&x){return x*y;}
template<class T>inline Jet<T> recip(const Jet<T>&x,T u){
 T c=u*u;
 return {u,-c*x.dt,c*(2*u*x.dt*x.dt-x.dtt),-c*x.da,-c*x.dq};
}
struct Model{I q,a,K,U,D,Dp,Dpp;};
template<class T>struct IU{Jet<T> I0,U0;};
template<class T>
inline IU<T> iu(Model m,T tt){
 auto [q,a,K,R,D,Dp,Dpp]=m; using J=Jet<T>;
 J one(T(1)),k{T(K)},t(tt,1,0,0,0),s=one-t,A(T(a),0,0,1,0),Q(T(q),0,0,0,1);
 J x=s*a; x.da=s.f;
 T dr=q+x.f;
 J r0(T(R),0,0,0,T(q*K-R-q*D));
 J rx(R-x.f*(q+.5*x.f)*D,
      a*dr*D,-sq(a)*(D+dr*Dp),-dr*s.f*D,
      q*K-R+q*x.f*D-dr*(I(1)-x.f)*D);
 auto meanD=[&](I mass,I m1,I m2,T base,T speed,T vt,T vs,I rt,I rs){
  // y=base+alpha*speed. partial_a=vt+alpha*vs. partial_t=rt+alpha*rs.
  return J(T(D*mass),T(Dp*mass*rt+Dp*m1*rs),
           T(Dpp*(mass*sq(rt)+2*m1*rt*rs+m2*sq(rs))),
           (mass*vt+m1*vs)*Dp,
           (mass*(I(1)-base)-m1*speed)*Dp-2*mass*D);
 };
 I third=I(1)/3,sixth=I(1)/6,twelfth=I(1)/12;
 J dxt=meanD(1,.5,third,x.f,t.f,s.f,0,-a,1);
 J c0x=meanD(.5,sixth,twelfth,0,x.f,0,s.f,0,-a);
 J cx0=meanD(.5,third,.25,0,x.f,0,s.f,0,-a);
 J cxa=meanD(.5,sixth,twelfth,x.f,a*t.f,s.f,t.f,-a,a);
 J invq(T(inv(q)),0,0,0,T(-inv(sq(q))));
 J invz(T(inv(q+a)),0,0,T(-inv(sq(q+a))),T(-inv(sq(q+a))));
 J ix=recip(Q+x,invLinear(q,a,tt));
 J g0=(r0*invq-x*c0x)*ix;
 J g1=(rx*ix-A*t*cxa)*invz;
 J Ij=s*(k-rx*ix+t*dxt)-(one+A)*t*s*rx*ix*ix+t*t*g1;
 J Uj=(t*t*t*(g1+cxa)-s*s*t*(g0+cx0)+s*t*(k-x*g0))*ix-s*s*g0;
 return {Ij,Uj};
}
template<class T>struct EGH{T e,g,h;};
template<class T>inline EGH<T> egh(Model m,T t,const IU<T>&ju,const IU<I>&zero){
 const auto& [i,u]=ju;I a=m.a,iz=inv(m.q+a);
 T Bi=(I(1)-t)*i.dt+t*(zero.I0.f*iz),Bu=(I(1)-t)*u.dt+t*(zero.U0.f*iz);
 return {i.f+a*(i.da-Bi),-2*u.f-a*(u.da-Bu),Bu-u.dq};
}
struct Measure{
 I h,m,t2,t3;double tau;
 I apply(const Poly&p)const{return h*p.c[0]+m*p.c[1]+t2*p.c[2]+t3*p.c[3];}
};
struct Cell{
 I valI{},valU{},e{},g{},h{},ri{},ru{},di{},du{},ir{},ur{},id{},ud{}; // g* q, h*q^2, ru*q, du*q, ur*q, ud*q
};
inline Cell local(Model m,Measure l){
 Poly::tr={0,l.tau};
 Poly t(0,1,0,0);
 auto qp=iu(m,t);auto z=iu(m,I(0));auto one=iu(m,I(1));
 auto r=egh(m,I(1),one,z);auto w=egh(m,t,qp,z);
 I q=m.q,Z=m.q+m.a;
 Cell c;
 c.valI=one.I0.f+l.apply(qp.I0.f); c.valU=q*(one.U0.f+l.apply(qp.U0.f));
 c.e=r.e+l.apply(w.e);
 c.g=q*(r.g+l.apply(w.g));c.h=sq(q)*(r.h+l.apply(w.h));
 c.ri=Z*z.I0.dt-z.I0.f; c.ru=q*(Z*z.U0.dt-z.U0.f);
 Poly::tr={0,1}; auto full=iu(m,t);
 c.di=-full.I0.dtt.eval();c.du=-q*full.U0.dtt.eval();
 Poly::tr={0,l.tau};
 // I and U as functions of the moving variation: split R(0) and D.
 auto response=[&](I r0,I D){
  Model x{m.q,m.a,0,r0,D,0,0};
  auto q0=iu(x,t);auto q1=iu(x,I(1));
  return std::array<I,2>{q1.I0.f+l.apply(q0.I0.f),q*(q1.U0.f+l.apply(q0.U0.f))};
 };
 auto A=response(1,0),B=response(0,ball(1));
 c.ir=A[0];c.ur=A[1];c.id=B[0];c.ud=B[1];
 return c;
}
