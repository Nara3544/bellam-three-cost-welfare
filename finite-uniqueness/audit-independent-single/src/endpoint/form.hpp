#pragma once
#include "wide/affine.hpp"
namespace endpoint {
using namespace wide;
struct Mat { A a,b,c; }; // symmetric ((a,b),(b,c))
inline Mat operator+(const Mat &m,const Mat&n){return {m.a+n.a,m.b+n.b,m.c+n.c};}
inline Mat operator-(const Mat &m,const Mat&n){return {m.a-n.a,m.b-n.b,m.c-n.c};}
inline Mat operator*(const A &x,const Mat&m){return {x*m.a,x*m.b,x*m.c};}
inline Mat addall(const Mat&m,const A&x){return {m.a+x,m.b+x,m.c+x};}
inline Mat shear(const Mat&m,double u){return {m.a,m.b+u*m.a,m.c+u*(m.b*2+u*m.a)};}
inline bool direct(const Mat&m){
 I a=m.a.range(),c=m.c.range();
 return a.l>0&&c.l>0&&(a*c-sq(m.b.range())).l>0;
}
inline bool pd(const Mat&m){
 if(direct(m))return true;
 if(m.a.c.l<=0)return false;
 return direct(shear(m,-m.b.c.mid()/m.a.c.mid()));
}
struct Core {
 A r,S,x,Q,r2,rq,iq,iq2,g,al,d,de,P0,chi,H,rW,r2U,twiceV,z,gain,EA;
 Core(A r_,A S_,A x_):r(r_),S(S_),x(x_),Q(r+S),r2(r*r),rq(r/Q),
             iq(inverse(Q)),iq2(iq*iq),g(expo(S+x)),al(g-1),d((1+r)*al-S),de(al-S),
             P0(expo(-S)),chi(P0*(1-expo(-x))),EA(expo(S)){
  A P=integ(r,Q,1);
  H=(1+Q)*P+P0-1;
  rW=(1+S)-rq*P0-r*(H+P);
  r2U=.5*((1+S)-rq*rq*P0-r*(rW+1-rq*P0-r*P));
  A y=1-P0-r*P,F=1-(1+S)*P0,Fp=-F+S*P0;
  twiceV=(1+S)*P-(4+Q)*y+F-iq*(F*iq+Fp);
  // H_max = S/r - (S - 1 + P0 - chi)/(r Q)
  z=(S*S+S*r-S+1-P0+chi)*iq/r-H-chi*iq2;
  gain=S+P-(1+r)*(natural(Q)-natural(r));
 }
};
struct Proof {
 const Core &o;
 A K,eta,div,kr;
 Mat a,b,c,D,R;
 std::array<Mat,3> ctrl;
 bool hat;
 // All matrices use the common factor r^2.
 Proof(const Core &u,I k,bool major):o(u),K(k),eta(major?I(1):I(-1)/3),
          div(major?I(1):I(4)/3),kr(k*u.r-u.d),hat(major){
  const auto& [r,S,x,Q,r2,rq,iq,iq2,g,al,d,de,P0,chi,H,rW,r2U,twoV,z,G2,EA]=o;
  A w=inverse(1+r);
  a=r2*addall({-1-Q-(1+r)*K,-1-K,0},al*w);
  b=r*addall({0,r*(1+K)-de,-2*al},-d*w);
  c={0,0,2*d};
  Mat base=addall({(r-1)*g*r2+(2*g*r2+d)*(1+S)+kr*r*S,
                   de*(1+S)-r2*g,0},g*w*r2);
  A e1=EA-1,e2=e1-S;
  Mat edge=iq2*(a+(2*rq)*b+(3*rq*rq)*c);
  edge.c=edge.c+(2*K*div*rq*rq*iq2)*(e1*Q-3*e2);
  D=base+H*a+rW*b+r2U*c+chi*edge;
  D.c=D.c-K*div*twoV*r2;
  A m=div*r2*.25;
  D=D-addall({m,0,0},m*w*w);
  A f0=r2,f1=r2+.5*(r2-4*r)*S,f2=EA*Q*Q-6*e1*Q+12*e2;
  ctrl[0]=a+3*b+6*c;
  ctrl[1]=a+(1.5*(1+rq))*b+(6*rq)*c;
  ctrl[2]=a+(3*rq)*b+(6*rq*rq)*c;
  // Bernstein controls divided by r^2, rQ, Q^2, respectively.
  ctrl[0].c=ctrl[0].c-K*div*f0;
  ctrl[1].c=ctrl[1].c-K*div*rq*f1;
  ctrl[2].c=ctrl[2].c-K*div*rq*rq*f2;
 }
 bool kernel(){
  if(!pd(D)||D.a.range().l<=0)return false;
  Mat t=shear(D,-D.b.c.mid()/D.a.c.mid());
  A schur=t.c-t.b*t.b/t.a;
  constexpr double p=5./32,h=57./64;
  R=p*D;R.c=R.c+(h-p)*schur;
  if(!pd(R)||!pd(D-R))return false;
  for(auto&m:ctrl)if(!pd(D-R+o.z*m))return false;
  return true;
 }
 template<class Check> bool depths(A s,double factor,const Check&check)const{
  const auto& [r,S,x,Q,r2,rq,iq,iq2,g,al,d,de,P0,chi,H,rW,r2U,twoV,z,G2,EA]=o;
  A L=-natural(s),u=1-s;
  A scale=eta*G2,hh=factor*(L-u),ww=factor*(u-s*L),uu=(factor*.5)*u*u;
  Mat Pu=hat?uu*c:Mat{};
  for(const A&p:{rq,s}){
    A l=p+s;
    Mat M0{(2*g*r2+d)*u-kr*(s-r*u),u*(de-kr*l),0};
    A b2=s*l;
    if(hat)b2=b2+p*p;
    Mat Mh=hh*(a+l*b+b2*c),Mw=ww*(b+l*c);
    Mat F0=R-scale*(M0+Pu),Fh=scale*Mh,Fw=scale*Mw;
    if(!check(F0)||!check(F0-Fh)||!check(F0-Fw)||!check(F0-Fh-Fw))return false;
  }
  return true;
 }
};
}

