#pragma once
#include "form.hpp"
namespace fixed {
struct Part {Triple g;I c;};
inline Part operator+(Part a,Part b){return {a.g+b.g,a.c+b.c};}
inline Part operator*(I k,Part a){return {k*a.g,k*a.c};}
struct Stage {
 Cell a;Prefix l;Suffix f;
 Triple P0,P1,R,A,B,M0;
 I kx,life,R2,lo;
 I duty=I(1)/16;
 I c=I(4)/5;
 void setup(const Surface&s,const Cell&X) {
   a=X;l.init(a);f.init(a);I q=a.q,Z=a.Z,v=a.a,b=a.b,k=l.k,j=a.del;
   A={inv(sq(Z)),-inv(q*Z),0};
   B={-j,-j,-1};
   I w=inv(1-I(0,k.h)*v),g=w*(1+w);
   R={j*(j*w-(1+v)*g),j*w-(1+v*j)*g,
      w-(1-q+v)*g-q*I(0,k.h)*w*(w+2)};
   I y=unit(v+b*f.T), u=inv(1-k*y);
   R2=y*u*(1+u);
   I p=I(11)/2*j*logweight(j)*(a.logpre+a.logsuf);
   P1={v/sq(Z)-p*sq(1+I(3)/(16*Z)),0,-p};
   I m=-c*sq(j/b);
   P0=both(m);
   kx=-v/(c*(q+Z));
   life=q/sq(q+v*(1-f.T));
   lo=a.L/(Z*a.Q);
   M0={-duty,I(0),-duty};
   if(a.last){
      I t=s.before(a.t,a.w,a.lim);
      M0.x=M0.x-v*t.h/sq(Z);
   }else M0=M0+s.correction(a.t,a.w,a.A,Z,v,a.lim);
 }
 Part Kpart(I P,I nu,I u,I H,I N)const {
   I q=a.q,b=a.b,v=a.a;
   I Y=-P*q*a.Z*N-c*q/(b*a.Z);
   I X=Y+P*(1+q);
   I e=(1+u+H*(1+.5*a.r)-.5*a.L-sq(v)*P*N)/b;
   return {P0+nu*A+P*B+kx*square(X,Y),e};
 }
 Part base(I H,I S,I N,I d,I xi,I U,I J,I T)const {
   I q=a.q,Z=a.Z,b=a.b,v=a.a;
   I y=sq(v)*N;
   I e=xi+U*(v/q+H-d*(1/a.Q+v/(q*Z)))+J*(v*(H+d*lo)+b*S-d*y)-d*T*R2*y;
   return {d*((U-q*J)*A+J*B+T*R),e/b};
 }
 Part rest(I H,I S,I d,Triple t)const {
   return {M0+d*(P1+H*f.geom.start+S*t),
           (a.logpre+(a.del-d*life)*S)/a.b};
 }
 bool check(Part p)const {
   auto [h,e,g]=p.g;I c=p.c.l;
   if(a.last)return (h-2*e*a.del+sq(a.del)*g+c*sq(a.q/a.Z)).l>0;
   if((h+c).l<=0||(g+c).l<=0)return false;
   return ((h+c)*(g+c)-sq(e+c)).l>0;
 }
 // Reference implementation on the full list of vertices. No Taylor models.
 bool test(bool silent=true)const {
   I Hs[]={f.H0,f.H1},Ds[]={a.dlo,a.dhi},Ls[]={f.lower,I(1)};
   int nh=a.last?1:2;
   for(int j=0;j<nh;++j)for(int v=0;v<nh;++v){
     I H=Hs[j];
     I S=a.last?I(0):Ls[v]*pospart(a.L-a.Z*H);
     I N=pospart(H-S);
     Part ks[]={Kpart(l.Pl,l.kl,l.nl,H,N),Kpart(l.Ph,l.kh,l.nh,H,N)};
     for(I d:Ds){
        Part y[12];int n=0;
        for(int s=0;s<2;s++){
           I xi=s?l.Rmax:I(0), e=s?l.g1:l.g0;
           I U[]={1+(1-a.s*.5)*e,1+e/(1-l.k*l.z)};
           I J[]={a.logpre-xi-e,a.logpre-l.beta*xi-l.tau*e};
           for(I u:U)for(I j:J)for(int i=0;i<=s;i++)
              y[n++]=base(H,S,N,d,xi,u,j,i?l.top*xi:I(0));
        }
        need(n==12,"prefix vertices");
        for(int u=0;u<(a.last?1:4);u++){
           Part R=rest(H,S,d,f.geom.values[u]);
           for(I K:{range(4.03),range(4.36)})for(auto k:ks){
             Part G=R+K*k;
             for(auto b:y){
                Part p=G+b;
                if(check(p))continue;
                if(!silent){
                  p.g.x.print("h");p.g.g.print("e");p.g.y.print("f");p.c.print("sum");
                  std::puts("");
                }
                return false;
             }
           }
        }
     }
   }
   return true;
 }
};
} // fixed
