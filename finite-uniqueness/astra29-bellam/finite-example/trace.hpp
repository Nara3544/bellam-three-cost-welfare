#pragma once
#include "interval.hpp"
namespace example {
// Ordinary coefficients through degree two in the direction parameter.
// The four channels are depths 0,1,2 in z and the exact value at z=1.
struct J {
 I x,y,z;
 J()=default;
 J(I v):x(v){}
 J(double v):x(v){}
 J(I a,I b,I c):x(a),y(b),z(c){}
};
inline J operator-(J a){return {-a.x,-a.y,-a.z};}
inline J operator+(J a,J b){return {a.x+b.x,a.y+b.y,a.z+b.z};}
inline J operator-(J a,J b){return {a.x-b.x,a.y-b.y,a.z-b.z};}
inline J operator*(J a,J b){
 return {a.x*b.x,a.x*b.y+a.y*b.x,a.x*b.z+a.y*b.y+a.z*b.x};
}
inline J inverse(J a){
 I v=inv(a.x),u=-a.y*v*v;
 return {v,u,-(a.z*v+a.y*u)*v};
}
inline J operator/(J a,J b){return a*inverse(b);}
inline I norm(J a,I h){return a.x.mag()+h*(a.y.mag()+a.z.mag()*h);}
struct D {
 J u[4];
 D()=default;
 D(J a,J b):u{a,b,J(0),a+b}{}
 D(J a,J b,J c,J d):u{a,b,c,d}{}
 J hat()const{return u[0]+u[1]+u[2];}
 J full()const{return u[3];}
 D shift()const{return {J(0),u[0],u[1],u[3]};}
};
inline D operator*(J a,D b){
 return {a*b.u[0],a*b.u[1],a*b.u[2],a*b.u[3]};
}
inline D operator+(D a,D b){
 return {a.u[0]+b.u[0],a.u[1]+b.u[1],a.u[2]+b.u[2],a.u[3]+b.u[3]};
}
inline I norm(D a,I h){
 auto sum=norm(a.u[0],h)+norm(a.u[1],h)+norm(a.u[2],h);
 return I(max(sum.h,norm(a.u[3],h).h));
}
struct Trace {
 int n;
 std::vector<D> b;
 J q,K;
 I error=0,eta=0;
 I radius,eps;
 Trace(int order,J r,I odds,I R=1.5,I h=I(1)/1000):n(order),b(order+1),q(r),K(odds),radius(R),eps(h){
    need(order>=2&&h.l>0&&R.l>=1,"order and norm");
 }
 // Initial constant Z=1+Q-C, then N zero rows with sum of directions +1.
 void start(J Z,I N){
   J invN(inv(N)),B=K+Z/q;
   J u(0,1,-invN.x*.5),u2(0,0,1),T=u2*(1-invN)*B*.5;
   b[0]=D(Z,T);
   b[1]=D(J(0),u*B-T-u2*(1+invN)*(Z/(q*q))*.5);
   b[2]=D(J(0),u2*invN*(Z/(q*q)));
   q=q+u;
 }
 void advance(J a){
   I R=radius,h=eps;
   need((norm(a,h)+R*norm(1-a,h)).h<=R.l&&((1+R)*norm(a,h)).h<=R.l,"substitution radii");
   J next=q+a,invZ=inverse(next),delta=a*invZ;
   I tau=R*norm(delta,h);
   need(tau.h<1,"pole");
   eta=max(eta.h,tau.h);
   D loop=b[n];
   for(int j=n-1;j>=0;--j)loop=b[j]+(-q)*loop;
   error=(error+powi(tau,n+1)*norm(loop,h))/(1-tau);
   // In-place shift A(a+t), followed by the two substitutions.
   for(int j=n-1;j>=0;j--)for(int k=j;k<n;k++)b[k]=b[k]+a*b[k+1];
   J P=1,H=1;
   D tail=invZ*b[0];
   for(int j=1;j<=n;j++){
      P=P*(1-a);H=-a*H;
      D rhs=a*tail;
      if(j==1)rhs=rhs+D(a*K,J(0));
      if(j<n)tail=invZ*(H*b[j]+a*tail);
      b[j]=P*b[j]+rhs.shift();
   }
   q=next;
 }
 struct Result{I full,major,ratio,err;};
 Result finish(){
   D v;for(const auto&t:b)v=v+t;
   I e=2*error/sq(eps);
   I f=2*(q.z-v.full().z)+ball(e.h),m=2*(q.z-v.hat().z)+ball(e.h);
   need(m.l>0,"majorant Hessian");
   return {f,m,1-f/m,e};
 }
};
inline J width(I a,I v){return {a,(1-a)*v,-.5*(1-a)*sq(v)};}
inline void domain(I r,I a,I n,I C){
 I L=n*ell(a),A=n*a;
 need(r.l>(I(9)/500).h&&r.h<41./128,"r");
 need(a.l>0&&a.h<(I(31)/100).l&&(L-I(11)/10).h<0,"width");
 need(A.l>(I(7)/20).h&&A.l>(I(63)/200+.5*r).h&&A.l>(I(27)/100+I(73)/100*r).h,"A");
 need((L-A).h<(I(37)/500).l,"excess");
 need((C-1-r-A-I(109)/25*r).h<0,"activation");
}
}
