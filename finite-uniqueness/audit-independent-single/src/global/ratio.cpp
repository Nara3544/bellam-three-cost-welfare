// Monotonicity of a_j/q_{j-1} from adjacent stationarity, normalized by K.
#include "interval.hpp"
using Box=std::array<I,4>;
static long nodes;static int deepest;
constexpr double K=9.0;
bool check(Box b, bool debug=false){
 auto [q,u,v,t]=b;
 if(!v.low((u+sq(u)/q).l))return true;
 if(!u.high(v.h))return true;
 // Use A^2 <= 2Kr, q=r+p.
 I r=I(0.009,0.56); if(!r.high(q.h))return true;
 if(!r.low((sq(pospart(q+u+v+t-r))/(2*K)).l))return true;
 I p=pospart(q-r);
 if((p+u+v+t).l>1)return true;
 // A>=p+u+v+t, C>= (1+q) exp(t) / [(1-u)(1-v)]
 I Cfull=(1+q)*expI(t)/(K*sq((1-u)*(1-v))); I C(max(Cfull.l,(expI(0.24)/(K*(1-u)*(1-v))).l));
 I Y=I(0,0.93)-p-u-v; if(!Y.low(t.l))return true;
 C=I(max(C.l,(I(0.15)/((1-u)*(1-v))).l));
 I sigma=expI(-I(1.101));
 // previous hazards <=u : product >= exp(-p*(1+u/(2(1-u))))
 double sm=max(sigma.l,((1-u)*(1-v)*expI(-p*(1+u/(2*(1-u))))).l);
 double f=sm>=.667?1.:(I(4)/(27*sq(I(sm))*(1-I(sm)))).h;
 double eh=(f*u*logI(q/r)).h;
 I e(0,max(0.,eh));
 I Z=q+u,R=Z+v*(1-t),s=1-t,w=Z+(1-u)*v*s,E=Z+v;
 I chi=pospart(logI(q/r)), ratio=inv(1+Y/E);
 I ae=C*(1+(u/q+v/Z)*ratio);
 // Include h_0/lambda(1) >= 1+(chi+u/q+v/Z)/(1+Y/E).
 I B0=ae+(C*ratio-f*u)*chi;
 C=ae+C*ratio*chi;
 I h=t*u+v*s,x=u*(1-v)*s;
 if(B0.l<=0)return false;
 // X,Y are physical. Kaux >=0, <=K+(vs)^2 e/w. N>=-2e vs/w.
 I Fk=1+sq(v*s)*e/w;
 I aux1=v*s*E/R-Z,aux0=v-u*(1+v*t/R);
 auto bracket=[&](I aux,I beta){
  // beta>=u>=u v s and Y>=N, Y>=0
  I nk=-2*e*v*s/w;
  return I(min(aux.l,0.),max(aux.h,0.))*Fk
       +v*pospart(u*v*s-beta*t)*nk;
 };
 // L in [ -h e/w, rho q/((q+x)w)].
 I invx=inv(q+x),invz=inv(w);
 I CxSmall=1-sq(u)*t*invx; // >=0 since u^2<=q(v-u)
 I lcoef1=-s*t*(q+2*u+v+sq(u)*(t+v*s)*invx)+sq(v*s)*t*invz;
 I aux_lb1=s+s*(t+v*s)*pospart(CxSmall)*e+(s*h-sq(t))*e+sq(v*s)*t*invz*e+s*t/R*bracket(aux1,Z);
 I lcoef0=lcoef1+q*(sq(t)*invz-s*(t+v*s)*invx-sq(s));
 I aux_lb0=s+s*(t+v*s)*(x-sq(u)*t)*invx*e+(s*h-sq(t)+sq(v*s)*t*invz+q*sq(t)*invz)*e+s*t/R*bracket(aux0,u);
 for(int rho:{0,1}){
  I L(-((h*e)/w).h,(rho*q*invx*invz).h);
  I g1=aux_lb1+lcoef1*L;
  I g0=aux_lb0+lcoef0*L;
  I rt=I(rho)*q/sq(Z) - e*(u/Z)*(1+q/Z);
  // lambda tail mass of (E+t) is Y.
  I res1=(E+t)*B0+Y*(C+g1),res0=(E+t)*I(max((C+rt).l,(B0+I(rho)*q/sq(Z)).l))+Y*(C+g0);
  if(debug){for(auto a:{q,u,v,t,r,p,Y,e,C,L,w,h,s,rt,g0,g1,res0,res1})a.print();printf(" rho %d\n",rho);}
  if(res0.l<=0||res1.l<=0)return false;
 }
 return true;
}
bool rec(Box b,int d,int Kd){
 ++nodes;deepest=max(deepest,d);if(check(b))return true;
 if(d>=Kd){for(auto a:b)a.print();std::puts(" unresolved");check(b,true);return false;}
 double best=-1;int ix=0;for(int i=0;i<4;i++){
  double scale= i==3?.4:(i==0?.025+b[0].l:.015+b[0].l*.6+b[i].l);
  if(b[i].wid()/scale>best){best=b[i].wid()/scale;ix=i;}
 }
 double m=b[ix].mid();Box c=b;c[ix].h=m;b[ix].l=m;
 return rec(c,d+1,Kd)&&rec(b,d+1,Kd);
}
int main(int argc,char**argv){envcheck();int kd=argc>1?atoi(argv[1]):50;
 bool ok=rec({I(0.009,1.5),I(0,0.42),I(0,0.42),I(0,.67)},0,kd);
 std::printf("%s %ld nodes maxdepth %d\n",ok?"PASS":"FAIL",nodes,deepest);
 return !ok;}
