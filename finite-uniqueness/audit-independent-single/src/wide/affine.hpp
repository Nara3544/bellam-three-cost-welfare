#pragma once
#include "fine/core.hpp"
namespace wide {
using fine::first;using fine::last;using fine::mass2;
// Affine form with four shared arguments in [-1,1]. The last coefficient
// is an interval enclosure of the entire nonlinear remainder.
struct A {
 I c,s[4],e;
 A()=default;
 A(I y):c(y){}
 A(double y):c(y){}
 A(I y,int i):c(y.mid()){s[i]=I((y-c).mag());}
 double rad()const {
  return up(up(s[0].mag()+s[1].mag())+up(s[2].mag()+s[3].mag()));
 }
 I dev() const { return ball(rad())+e; }
 I range()const {return c+dev();}
};
inline A operator-(A a){
 a.c=-a.c;a.e=-a.e;for(auto&v:a.s)v=-v;
 return a;
}
inline A operator+(A a,const A&b){
 a.c=a.c+b.c;
 for(int i=0;i<4;i++)a.s[i]=a.s[i]+b.s[i];
 a.e=a.e+b.e;return a;
}
inline A operator-(A a,const A&b){
 a.c=a.c-b.c;
 for(int i=0;i<4;i++)a.s[i]=a.s[i]-b.s[i];
 a.e=a.e-b.e;return a;
}
inline A operator*(A a,double b){
 a.c=a.c*b;a.e=a.e*b;for(auto&t:a.s)t=t*b;return a;
}
inline A operator*(double b,A a){return a*b;}
inline A operator*(const A&a,const A&b){
 A f(a.c*b.c);
 for(int i=0;i<4;i++)f.s[i]=a.c*b.s[i]+a.s[i]*b.c;
 f.e=a.c*b.e+a.e*b.c+a.dev()*b.dev();
 return f;
}
inline A function(const A&u,I val,I diff,I half){
 A f(val);
 for(int i=0;i<4;i++)f.s[i]=u.s[i]*diff;
 f.e=diff*u.e+half*sq(u.dev());
 return f;
}
inline A inverse(const A&u){
 I y=inv(u.c);
 return function(u,y,-sq(y),sq(y)*inv(u.range()));
}
inline A operator/(const A&a,const A&b){return a*inverse(b);}
inline A expo(const A&u){
 I y=expI(u.c);
 return function(u,y,y,.5*expI(hull(u.range(),u.c)));
}
inline A natural(const A&u){
 return function(u,logI(u.c),inv(u.c),-.5/sq(hull(u.c,u.range())));
}
// U(x,y) = exp(scale*x) * integral_x^y exp(-scale*s)/s ds.
// V(x,y) = exp(-y) * integral_x^y exp(s)/s ds.
inline A integ(const A&x,const A&y,int scale){
 I k=scale;
 I d=expI(k*(x.c-y.c));
 I out=k.l<0?last(x.c,y.c):first(k*x.c,k*y.c);
 I X=hull(x.range(),x.c),Y=hull(y.range(),y.c);
 I D=expI(k*(X-Y));
 I fx,fy,fxx,fyy,fxy;
 // Bound the value around the center by the mean value theorem.
 if(scale>0){
  fx=k*out-1/x.c;fy=d/y.c;
  // Variation in x for fixed y.c, then in y.
  I g=expI(k*ball(x.dev().mag()))*out-ball(x.dev().mag())*expI(k*ball(x.dev().mag()))/X+D/Y*y.dev();
  fxx=k*(k*g-1/X)+inv(sq(X));fxy=k*D/Y;fyy=-(k+1/Y)*D/Y;
 }else{
  // V(x,y), derivative in y = 1/y - V.
  d=expI(x.c-y.c);D=expI(X-Y);
  fx=-d/x.c;fy=1/y.c-out;
  I g=expI(ball(y.dev().mag()))*out+ball(y.dev().mag())*expI(ball(y.dev().mag()))/Y-D/X*x.dev();
  fxx=(1/X-1)*D/X;fxy=D/X;fyy=g-1/Y-inv(sq(Y));
 }
 A a(out);
 for(int j=0;j<4;j++)a.s[j]=fx*x.s[j]+fy*y.s[j];
 a.e=fx*x.e+fy*y.e+.5*(fxx*sq(x.dev())+fyy*sq(y.dev()))+fxy*x.dev()*y.dev();
 return a;
}
inline A mass(const A&x,const A&y){
 // M2(x,y) differentiated in the two endpoints.
 I X=hull(x.range(),x.c),Y=hull(y.range(),y.c);
 I out=mass2(x.c,y.c-x.c);
 I logc=logI(y.c/x.c);
 I fx=(first(x.c,y.c)-logc)/x.c;
 I fy=(logc-last(x.c,y.c))/y.c;
 I R=logI(Y/X),P=first(X,Y),V=last(X,Y);
 I fxx=P/X+(R-P)/sq(X);
 I fyy=V/Y-(R-V)/sq(Y);
 I fxy=(expI(X-Y)-1)/(X*Y);
 A a(out);
 for(int j=0;j<4;j++)a.s[j]=fx*x.s[j]+fy*y.s[j];
 a.e=fx*x.e+fy*y.e+.5*(fxx*sq(x.dev())+fyy*sq(y.dev()))+fxy*x.dev()*y.dev();
 return a;
}
}
