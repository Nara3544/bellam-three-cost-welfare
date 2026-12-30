#pragma once
#include "interval.hpp"
namespace ch {
struct V {
 I x,y;
};
inline V operator+(V a,V b){return {a.x+b.x,a.y+b.y};}
inline V operator*(I k,V a){return {k*a.x,k*a.y};}
struct Fun {
 I x,d,e,f,u;
 Fun(I n0,I n1,I n2,I n3,I k){
   x=n0;d=n1+2*k*n0;e=n2+2*k*d-sq(k)*n0;f=n3-sq(k)*d;u=k;
 }
 V apply(I p,I b,I Y,I W)const{
   I A=inv(1-u*b), t=1-(1-b)*Y;
   I m=(e+f*b)*sq(A);
   I D=inv(1-u*t);
   I tail=W*Y*(d+t*(2*e+f*t*(3-u*t))*cube(D));
   return {x/p-d-b*m+tail,-(p+b)*m+tail};
 }
};
inline V prefix(I k,I p,I b,I Y,I W){
 I t=1-(1-b)*Y;
 I A=inv(sq(1-k*b));
 I tail=W*Y*(2*k-1-k*t)/cube(1-k*t);
 return {1/p-(2*k-1-b*sq(k))*A+tail,(p+b)*(k*(2-3*k)+b*sq(k)*(2*k-1))*A+tail};
}
struct Source {
 Fun X,Y;
 Source(I Z,I k,I v,I t,I d,I l):
  X((t*(2*t-1-k*sq(t))-Z*v)*d/Z,v*(4*t-1-3*k*sq(t)+Z)*d/Z,
     sq(v)*(2-3*k*t)*d/Z,-cube(v)*k*d/Z,l),
  Y(-v*t*(2-k*t)*d,v*(4*t-2+k*t*(2-3*t))*d,
     sq(v)*(2+k*(1-3*t))*d,-cube(v)*k*d,l){}
};
inline Source geom(I Z,I k,I u){
 I t=1-u,d=inv(1-k*t);I l=k*u*d;l.high(k.h);
 return {Z,k,u,t,sq(d),l};
}
inline double fnorm(V x,V y,I mi,I mj){
 I a=x.x*mi*mj,b=x.y*mi,c=y.x*mj,d=y.y;
 double t=(sq(a)+sq(b)+sq(c)+sq(d)).h;
 I u=sq(a)+sq(c),v=sq(b)+sq(d);
 I s=.5*(u+v+root(sq(u-v)+4*sq(a*b+c*d)));
 return min(t,s.h);
}
inline I delta(I a,I q){
 return {(I(a.l)/(q.h+I(a.l))).l,(I(a.h)/(q.l+I(a.h))).h};
}
inline I F(I a,int n){
 // excess(a)/a for 0<=a<=.31, a cheap upper for position bounds
 I s=I(0,2)/n;
 for(int i=n-1;i>=2;--i)s=I(1)/i+a*s;
 return a*s;
}
inline I expmin(I x,I y){
 return {min(x.l,y.l),min(x.h,y.h)};
}
inline I expmax(I x,I y){
 return {max(x.l,y.l),max(x.h,y.h)};
}
inline I rfloor(I R,I x){
 // Increasing R and x, decreasing r in (1+r) exp(R-r+x)-1-R-4.36r.
 I r=max(range(.018).l,(R+x-range(1.1)).l);
 I c=I(R.l)+x.l;
 // Fixed-point contraction for a necessary lower bound, using an upper r.
 I hi=I(41)/128;
 for(int j=0;j<4;j++){
    I y=((1+hi)*expI(c-hi)-1-R.l)/range(4.36);
    r=I(max(r.l,min(R.l,y.l)));
    if(r.l>hi.h)return r;
    
    I slope=hi*expI(c-r)/range(4.36);
    // h(r)=h(hi)+ integral_r^hi s*exp(c-s)/4.36 ds
    // Lower bound the decreasing function by a line through r.lo.
    // h(r_true)>=h(r.lo)-slope*(r_true-r.lo).
    I v=((1+r)*expI(c-r)-1-R.l)/range(4.36);
    r=I(max(r.l,min(R.l,(r+(v-r)/(1+slope)).l)));

 }
 return r;
}
inline I Qceil(I r,I x){
 I z=I(r.h);
 I Q=z+range(1.1)-x.l;
 for(int j=0;j<5;j++){
   if(Q.h<=z.h)break;
   Q=I((z-x.l+logI((1+Q+range(4.36)*z)/(1+z))).h);
 }
 return Q;
}
inline I mass(I q,I r,I a,I Z,I u){
 I L=logI(q.h/r);
 I A=(1-I(3)/5*q.l)*L+I(3)/5*(q.h-r);
 I h=min(a.h,(q.h-r).h);
 I k=I((h/(r+h)).h);
 I z=I(((1-a)*u).l);
 I e=1-z;
 I d=min(k.h,inv(1+z).h);
 I v=inv(1-e*d);
 I m=L*v*(1+pospart(e-.5)*d*v);
 if(k.h>=inv(1+z).l)m=expmax(m,L*(1-.5*k)/(4*k*(1-k)*z));
 I b=z*expI(r-q.h-range(.074));
 I p=I(A.h)/sq(1-k*(1-b));
 return Z*u*expmin(p,m);
}
} // namespace ch

