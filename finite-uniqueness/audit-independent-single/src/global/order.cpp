// ORDER with the global stationary bounds.
#include "interval.hpp"
using Box=std::array<I,5>;
static long long nodes;static int deepest;
constexpr double K=9.0;
bool check(Box b,bool debug=false){
 auto [r,p,u,rat,t]=b;
 I q=r+p,v=nonneg(rat*u),s=1-t,Z=q+u,E=Z+v,V=Z+v*s;
 I x=u*(1-v)*s,y=u*(1-v*s),w=Z+(1-u)*v*s,h=u*t+v*s;
 I Y(0,0.93);if(!Y.low(t.l)||!Y.high((I(0.93)-p-u-v).h))return true;
 I sigma=expI(-I(1.101));
 I A=p+u+v+Y;if(!A.low(0.24))return true;
 I ex=excess(u)+excess(v);
 for(int j=0;j<3;j++){
  if(!A.high((logI(1+(K*r+A)/(1+r))-ex).h))return true;
 }
 if(!Y.high((A-p-u-v).h))return true;
 I d=(1+r)*(expI(I(A.l)+ex)-1)-A.l;
 if(d.l>(K*r).h)return true;
 I C=(1+r)*expI(A+ex)/(K*(1-u)*(1-v));
 double sm=max(sigma.l,((1-u)*(1-v)*expI(-p*(1+u/(2*(1-u))))).l);
 double f=sm>=.667?1.:(I(4)/(27*sq(I(sm))*(1-I(sm)))).h;
 I e=I(0,(f*u*logI(1+p/r)).h);
 // Lower bounds for b=d/K and C/[K(1-u)(1-v)]. Here d is only a lower bound.
 I pp=expI(-p),d0=d/K;
 auto aux=[](double t){return I(t)-1+expI(-I(t));};
 d0=I(max(d0.l,(A/(1+(1+r+A)/d+7.0)).l));
 C=I(max(C.l,(I(0.15)/((1-u)*(1-v))).l));
 I rho=I(0,1);
 if(!rho.low(((pp*d0+r*(1-pp)+aux(p.l)-e*p*(q+r))/q).l))return true;
 I yub=I(0,min(.25,(u/(r+u)).h));I term=p-1+pp;
 if(!rho.low((d0/q-yub*term).l))return true;
 // g: full formula
 I A1= t*t/w-s*(t+v*s)/(q+x)-sq(s);
 I A0=t*(t-s)-s*(E+u*t)-s*(t+v*s)*u*(h+t)/(q+x)+s*v*t*(h-t)/w;
 for(double rh:{rho.l,1.}){
  I R=rh;
  I J=1-v*s*R*q/((q+y)*w),Y1=R*q/sq(q+y);
  I Nlo=-2*e*v*s/w;
  I L(-(h*e/w).h,(R*q/((q+x)*w)).h);
  I ff=A1*L-s*(t+v*s)/(q+x)*e+t*s/V*((1+v*t/V)*J-v*(Y1-t*Nlo));
  I gg=s+A0*L-s*(t+v*s)*u*(h+t)/(q+x)*e+s*(h+v*t*(h-t)/w)*e+s*t*v/V*(J-u*v*s*(Y1-Nlo));
  I f0=(R-sq(u)*e/(Z+u))/sq(Z),g0=(R-u*e)/Z;
  I F=(E+t)*f0+Y*ff;
  I G=(E+t)*(g0+C)+Y*(gg+C);
  if(debug){
   for(auto z:{r,p,u,rat,t,q,A,C,d,Y,e,R,L,ff,f0,F,gg,G})z.print();
   puts("");
  }
  if((v*F+(1-rat)*G).l<=0 && min(F.l,G.l)<=0)return false;
 }
 return true;
}
bool rec(Box b,int d,int Kd){
 ++nodes;deepest=max(deepest,d);if(check(b))return true;
 if(d>=Kd){for(auto a:b)a.print();std::puts(" unresolved");check(b,true);return false;}
 double best=-1;int ix=0;for(int i=0;i<5;i++){
  double scale= i==4?.12+b[0].l+b[1].l+b[i].l:i==3?.65:i==2?.02+b[0].l+b[1].l*.4+b[i].l:.015+b[0].l+b[1].l*.6;
  if(b[i].wid()/scale>best){best=b[i].wid()/scale;ix=i;}
 }
 double m=b[ix].mid();Box c=b;c[ix].h=m;b[ix].l=m;
 return rec(c,d+1,Kd)&&rec(b,d+1,Kd);
}
int main(int argc,char**argv){
 envcheck();int kd=argc>1?atoi(argv[1]):55;
 bool ok=rec({I(0.009,0.56),I(0,0.93),I(0,0.42),I(0,1),I(0,.67)},0,kd);
 std::printf("%s %lld nodes maxdepth %d\n",ok?"PASS":"FAIL",nodes,deepest);
 return !ok;
}
