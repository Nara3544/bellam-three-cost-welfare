#pragma once
#include "width.hpp"
// A triple carries the left and right values and their difference
// divided by u. The scaled difference is computed without division by u.
namespace bend{
using P=Poly;
struct J{
 P l,r,d;
 J(double x):l(x),r(x),d(0){}
 J(I x):l(x),r(x),d(0){}
 J(P x):l(x),r(x),d(0){}
 J(P a,P b,P c):l(a),r(b),d(c){}
};
inline J operator+(const J&a,const J&b){return {a.l+b.l,a.r+b.r,a.d+b.d};}
inline J operator-(const J&a,const J&b){return {a.l-b.l,a.r-b.r,a.d-b.d};}
inline J operator*(const J&a,const J&b){return {a.l*b.l,a.r*b.r,a.d*b.r+a.l*b.d};}
inline P inverse(P x){
 I q=x.c[0],b=x.c[1];
 need(x.c[2].has(0)&&x.c[3].has(0),"affine denominator");
 I j=inv(q),r=-b*j;
 return {j,j*r,j*sq(r),cube(r)/(q+b*P::tr)};
}
inline J invj(J a){auto l=inverse(a.l),r=inverse(a.r);return {l,r,-a.d*l*r};}
struct FG{J f,g;};
struct Test{
 I q,u,v,w,K,U,D,D1,Ch,br,bl; // bLeft=bl,bRight=br
 Measure l;
 I z1{},z2{},vU{},wU{},Up{},du{},Ds{},Dp{};
 void init(){
  z1=q+u;z2=z1+v;
  vU=1+v*bl;
  wU=vU*(1+w*br);
  du=K*z1-U-(1-u)*(q+u*.5)*D;
  Up=U+u*du;
  I X(0,u.h);
  I rx=U-X*(q+X*.5)*D;
  Ds=2*z1*rx/cube(q+X)+X*D/(q+X);
  Dp=sq(1-u)*D+sq(u)*Ds;
 }
 J avg(J x,J y,I mass,I first)const{
  P a=(1-x.r+x.d)*(mass-first)*D1+(1-y.r+y.d)*first*D1;
  return {D*mass,Dp*mass,sq(1-u)*a+mass*(u*Ds-(2-u)*D)};
 }
 FG compute(P t,bool extra)const{
  J T=extra?J(w*(1-t)):J(t+w*(1-t),t,-wU*(1-t));
  J Q(q,z1,1),A(u,v,v*bl),B(v,w,vU*w*br),Z=Q+A;
  J S=1-T,x=A*(1-B)*S,y=A*(1-B*S),z=y+B*S,b=T+(A+B-A*B)*S,l=A*T+B*S;
  J U0=J(U,Up,du),beta=A*invj(Q),xi=B*invj(Z),c=Q*Z*invj(U0),k=K*c;
  J Af=invj(1+beta*(1-B)*S),V=invj(1+xi*S),Bd=invj(1+(1-A)*xi*S),Yf=invj(1+beta*(1-B*S));
  auto R=[&](J x){return 1-x*(Q*avg(0,x,1,.5)+x*avg(0,x,.5,I(1)/3))*invj(U0);};
  J ex=c*avg(x,z,.5,I(1)/6),ez=c*avg(x,z,.5,I(1)/3),ey=c*avg(y,z,.5,I(1)/6);
  J vZ=invj(Z),ed=c*avg(z,b,1,.5);
  J L=R(x)*Af*Bd-l*ex*Bd*vZ, N=L-l*(L+ez)*Bd*vZ;
  J Y0=R(y)*Yf;
  J Y=Y0*(1+beta*B*S*Yf),M=k-B*S*Bd*(Y0-B*S*ey*vZ);
  J F=T*T*Bd*(L+ez)-S*(T+B*S)*(1+beta*(T+B*S)*Af)*(L+ex)-Z*S*S*L+T*S*V*((1+xi*T*V)*M-B*(Y-T*N));
  J G=T*S*((0-Q-2*A-B-A*beta*(T+B*S)*Af)*L)+B*xi*S*S*T*Bd*L
        +k*S+S*(T+B*S)*(1-A*beta*T*Af)*ex
        +(S*l-T*T+B*xi*S*S*T*Bd)*ez+(1-A)*T*S*ed
        +T*S*V*((xi*S*(1+xi)*V-1)*M+B*(1-A*xi*S)*(Y-N)+B*S*N);
  return {F,G};
 }
 std::array<I,6> make(P t,bool root)const{
  auto a=compute(t,false),b=compute(t,true);
  P add=wU*t*inverse(z2+w*(1-t));
  auto av=[&](P f){return root?f.c[0]:l.apply(f);};
  return {av(a.f.l+u*add*b.f.l),av(a.g.l+u*add*b.g.l),
          av(a.f.r),av(a.g.r),
          av(a.f.d-add*b.f.l),av(a.g.d-add*b.g.l)};
 }
 std::array<I,6> coefficients(){
  init();
  P::tr={0,l.tau};auto s=make(P(0,1,0,0),false);
  P::tr=0;auto r=make(P(1),true);for(int i=0;i<6;i++)s[i]=s[i]+r[i];
  auto [f,g,h,j,df,dg]=s;
  J Q(q,z1,1),Z(z1,z2,vU),U0(U,Up,du),A(u,v,v*bl),B(v,w,vU*w*br);
  J ch=Ch*Q*Z*invj(U0)*invj(1-A)*invj(1-B);
  g=g+ch.l.c[0];j=j+ch.r.c[0];dg=dg+ch.d.c[0];
  return {f,g,h,j,df,dg};
 }
 I run(){
  auto [f,g,h,j,df,dg]=coefficients();
  I dl=g+f,dr=j+h;
  need(dl.l>0&&dr.l>0,"bend denominator");
  I p=bl*z1,x=br*z2;
  need(p.cut(f/dl)&&x.cut(h/dr)&&p.cut(1-g/dl)&&x.cut(1-j/dr),"bend ratio");
  I ds=((1-p)*df-p*dg)/dr;
  need(ds.cut(((1-x)*df-x*dg)/dl),"b divided difference");
  if(u.l>0)need(ds.cut((x-p)/u),"b difference");
  I result=(z1*ds-vU*p+(p*z2+x*z1)*(p/z1-1)-z1*(x-z2))/(z1*z2);

  I c=p.mid(),z=z1.mid(),dx=p-c,dz=z1-z;
  I quadratic=2*sq(c)-(1+3*z)*c+sq(z)+(4*c-1-3*z)*dx+(2*z-3*c)*dz+2*sq(dx)-3*dx*dz+sq(dz);
  I center=((z1+u*(p-2*z1))*ds+quadratic+v*(z1-p))/(z1*z2);
  need(result.cut(center),"quadratic");
  bl=cap(bl,p/z1);br=cap(br,x/z2);
  return result;
 }
};
}
