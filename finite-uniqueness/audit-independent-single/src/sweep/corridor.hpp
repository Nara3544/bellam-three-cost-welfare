#pragma once
#include "column.hpp"
#include "uniform.hpp"
namespace sweep {
// Variables inherited from affine restrictions at both potential solutions.
struct Cone{
 I r,A,K,p,U,V;
 // Lines (intercept, slope) for ma_i as a function of q-r.
 std::vector<std::pair<double,double>> ceil,floor;
 I ratio{0,1.e3};double xcap=5;
 I limit(I q,I s)const {
   I y(U.l,V.h);
   // a_i/q_{i-1} lies between the endpoint ratios, at each solution.
   if(!y.cut(ratio*q))return I(U.l,V.h);
   for(auto [b,h]:ceil)if(!y.high((b+h*s).h))return I(U.l,V.h);
   for(auto [b,h]:floor)if(!y.low((b+h*s).l))return I(U.l,V.h);
   return y;
 }
};
struct Frame {
 I t,s,q,u,a,Z,y;
 int end;
 I d1,d2;
 struct Field{I R,D,b0;};
 Field cost,unit;
};
struct Corridor {
 Cone c;
 int n;
 std::vector<double> g;
 std::vector<Frame> cell;
 I r,A,K,p,Q,C,d,x,h,P,alpha,beta,L,Ch,hzero;
 Frame::Field last[2];
 bool ok=true;
 Corridor(Cone lim,int bins):c(lim),n(bins),g(n+1),cell(n),r(c.r),A(c.A),K(c.K),p(c.p),Q(r+A){
   // Non-uniform, binary grid in [0,1].
   for(int j=0;j<=n;j++)g[j]=std::expm1(j*(2.25/n))/std::expm1(2.25);
   g[0]=0;g[n]=1;
   for(int i=0;i<n;i++)need(g[i]<g[i+1],"lattice");
   alpha=p*c.V;beta=p*c.ratio;L=logI(1+A/r);
   I s2=join(sq(A),sq(A)+(A-c.U)*(c.V-A));
   x=p*s2*I(.5,(.5+alpha/(3*(1-alpha))).h);
   x.high((p*c.xcap).h);
   P=expI(-A-x);
   C=(1+r)*expI(A+x);
   d=join((1+I(r.l))*(expI(I(A.l)+x.l)-1)-A.l,(1+I(r.h))*(expI(I(A.h)+x.h)-1)-A.h);
   need(Q.h<1&&r.l>0&&p.l>=0&&alpha.h<.2&&x.l>=-1.e-300&&A.l>0,"corridor");
   need((beta*(1-P)+4*alpha/3).h<1,"discount cap");
   need((K+r*K-d).l>0,"row source cap");
   need(r.l>.01&&K.h<5&&d.h<2&&d.l>0&&(A+x).h<1.1,"prefix limits");
   h=1+hbound(r,A,Q,x,alpha,beta,p*c.U);Ch=C*h;
   hzero=mass0(r,A);
   for(int i=0;i<n;i++){
     auto&v=cell[i];v.t=I(g[i],g[i+1]);v.s=A*v.t;v.q=r+v.s;
     v.u=c.limit(v.q,v.s);
     if(v.u.l<=0){ok=false;return;}
     v.a=p*v.u;v.Z=v.q+v.a;
     v.y=pos(A*(1-v.t)-v.a);
     v.end=index((v.t+v.a/A).h);
   }
   if(!prefix(true)||!prefix(false)){ok=false;return;}
   higher();
 }
 int index(double t)const{return min(n-1,max(0,int(std::upper_bound(g.begin(),g.end(),t)-g.begin())-1));}
 I length(int i)const{return A*(I(g[i+1])-g[i]);}
 I weight(int i)const{return length(i)/((r+A*g[i])*(r+A*g[i+1]));}
 I tau(I y)const{return pos(1-expI(-y-x));}
 I mass0(I z,I y)const{
   I hc0=(1+hc(z,Q)+expI(-y)/Q)/(1+Q);
   I delta=alpha*y/(z*Q);
   I a=tau(y);
   I f=-.5+beta/6+a*y*inv(Q);
   I corr=join(-.5*delta,pos(f)*delta+.5*(1+beta)*alpha*logI(1+y/z));
   return hc0+corr;
 }
 I rc(I s,bool one)const{
   if(one)return expI(-s);
   auto aux=[](double y){return I(y)-1+expI(I(-y));};
   I P0=expI(-s);
   return d*P0+K*(r*(1-P0)+join(aux(s.l),aux(s.h)));
 }
 static void spread(Vec&x,std::vector<bool>&have,int i,int j,I v){
   for(int l=i;l<=j;l++){x[l]=have[l]?hull(x[l],v):v;have[l]=true;}
 }
 bool prefix(bool one){
   I k=one?I(0):K,initial=one?I(1):d;
   for(auto&v:cell){
      auto &f=one?v.unit:v.cost;
      I base=rc(v.s,one);
      f.R=I(0,(base+k*alpha*v.s).h);
      f.D=I(0,1.e4);
   }
   for(int pass=0;pass<3;pass++){
     Vec source(n),cost(n);std::vector<bool> sd(n),sr(n);
     for(int i=0;i<n;i++){
        auto&v=cell[i];auto&f=one?v.unit:v.cost;
        I a=v.a,w=v.u,q=v.q,Z=v.Z,S=v.s+a;
        I rate=Column::rate(expI(-v.y-x));
        I b=join(q/Z,rate);
        I R=f.R-I(0,(f.D*a*(q+a*.5)).h);
        I c0=2*w*b*pos(R)*expI(2*S-I(0,(2*x).h));
        spread(source,sd,i,v.end,c0);
        I term=k-(initial+k*(1-r))*expI(-v.s)*(.5-a/6+I(0,sq(a).h)/24);
        I c1=expI(S-I(0,x.h))*(w*term-(1-a)*(q+a*.5)*f.b0);
        if(pass)spread(cost,sr,i,v.end,c1);
     }
     I t=0,e=0;
     for(int i=0;i<n;i++){
        auto&v=cell[i];auto&f=one?v.unit:v.cost;
        I z=weight(i)*source[i],h=length(i)*cost[i];
        I value=expI(-2*v.s)*(t+I(0,1)*z);
        if(pass)f.b0.cut(value);else f.b0=value;
        if(!f.D.cut(p*f.b0))return false;
        if(pass&&!f.R.cut(rc(v.s,one)+p*expI(-v.s)*(e+I(0,1)*h)))return false;
        t=t+z;e=e+h;
     }
     if(pass){
       I R=rc(A,one)+p*expI(-A)*e;
       if(pass==1)last[one].R=R;else if(!last[one].R.cut(R))return false;
       last[one].D=p*expI(-2*A)*t;
     }
   }
   for(auto&v:cell){
     auto&f=one?v.unit:v.cost;
     if((f.R-v.a*(v.q+v.a*.5)*f.D).l<=0)return false;
   }
   return true;
 }
 void higher(){
   Vec M(n),N(n);I u=0,b=0;
   for(int i=0;i<n;i++){
     Frame&v=cell[i];I q=v.q,Z=v.Z,a=v.a,d=v.cost.D,R=v.cost.R;
     I z=q+a*expI(-v.y-x);
     I v1=sq(a)*Z*(3*d*inv(sq(z))+6*R*inv(sq(sq(z))));
     for(int j=i;j<=v.end;j++)M[j].h=max(M[j].h,v1.h);
     u=u+length(i)*M[i];
     v.d1=ball(u.h);
     I v2=cube(a)*Z*(4*u/sq(z)+12*d/cube(z)+24*R/powi(z,5));
     for(int j=i;j<=v.end;j++)N[j].h=max(N[j].h,v2.h);
     b=b+length(i)*N[i];
     v.d2=ball(b.h);
   }
 }
 Measure law(I z,I y,bool alt)const{
   I b=tau(y),H=alt?mass0(z,y):hbound(z,y,Q,x,alpha,beta,p*c.U);
   need(H.l>=0,"mass");
   I M=pos(alt?1-z*H:y-z*H),T(0,(b*M).h);
   if(H.h>0)T.low((sq(M)/H.h).l);
   if(alt){
     I e=pos(1-expI(-y-I(0,x.h)));
     I k=pos(M-e/Q),j=pos(H-inv(Q));
     I v=sq(e)/Q;
     if(j.h>0)v=v+sq(k)/j.h;
     T.low(v.l);
   }
   if(!alt)T.cut(second(z,y,Q,x,alpha,beta,hc(z,Q)));
   I B(0,(b*T).h);
   if(M.h>0)B.low((sq(T)/M.h).l);
   return {H,M,T,B,b.h};
 }
};
}
