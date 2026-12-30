#pragma once
#include "location.hpp"
#include "defect.hpp"
namespace sweep {
// Time is t=(i-1)p. A bin represents all stages at times in that interval.
// No assumption about how many bins are occupied by the path.
struct TimeStep {
 bool live=true;
 I t,w,x,pre,left,q,Z,c,a,y,preR,preD,preV,preL;
 I sumF,sumB,xi,G,H,E,T,F,tau,R,d,g;
 std::vector<int> next,prev;
};
struct Phase {
 int n;
 std::vector<TimeStep> u;
 explicit Phase(const Window&w,int size=23):n(size+1),u(n+1){
   need((w.p.l*I(size)).l>1,"acyclic time");
   for(int i=0;i<=n;i++){
     auto&s=u[i];
     s.t=i==0?I(0):i==n?1-w.p:I(i-1,i)/(n-1);
     if(i&&i<n&&(!s.t.low(w.p.l)||!s.t.high((1-2*w.p).h))){s.live=false;continue;}
     s.w={w.U.l,w.V.h};s.pre={0,w.A.h};s.left=s.pre;s.y=s.pre;
     s.x={.001,200};s.q=s.Z={.01,1.33};s.c={0,1};s.a={0,.321};
     s.xi={0,100};s.G={0,5};s.T=s.F=s.E=s.tau={0,1};s.H={0,100};
     s.preR=s.preL=ball(1.e4);s.preD=s.preV={0,1.e4};
   }
   for(int i=0;i<n;i++)if(u[i].live)for(int k=i+1;k<=n;k++)if(u[k].live){
      if((u[i].t+w.p).meets(u[k].t)){u[i].next.push_back(k);u[k].prev.push_back(i);}
   }
 }
 static void put(I&x,I y,bool old){x=old?hull(x,y):y;}
 bool trim(TimeStep &s,int j,const Window&b){
   I p=b.p,r=b.r,A=b.A,Q=r+A,t=s.t;
   if(j==n){if(!t.cut(1-p)||!s.w.cut(b.V)||!s.y.cut(0))return false;}
   if(!j&&(!s.w.cut(b.U)||!s.pre.cut(0)))return false;
   s.t=t;
   if(!s.x.low((r/b.U).l)||!s.x.high((r/b.U+t).h)||
      !s.x.high((Q/b.V-p).h)||!s.x.low((Q/b.V-1+t).l))return false;
   if(!s.pre.low(max((r*(expI(logI(1+A/r)*t)-1)).l,(t*b.U).l))||!s.pre.high((t*A).h))return false;
   if(!s.w.cut(I(b.U.l,b.V.h))||!s.left.cut((1-t)*I(A.l,b.V.h)))return false;
   if(j<n&&!s.y.cut(pos(1-t-p)*I(A.l,b.V.h)))return false;
   for(int it=0;it<2;it++){
     if(!s.a.cut(p*s.w)||!s.w.cut(s.a/p))return false;
     if(!s.y.cut(s.left-s.a)||!s.left.cut(s.y+s.a))return false;
     if(!s.pre.cut(A-s.left)||!s.left.cut(A-s.pre))return false;
     if(!s.q.cut(r+s.pre)||!s.q.cut(Q-s.left)||!s.Z.cut(s.q+s.a)||!s.Z.cut(Q-s.y))return false;
     if(!s.q.cut(s.w*s.x)||!s.w.cut(s.q/s.x)||!s.x.cut(s.q/s.w))return false;
     if(!s.w.cut(s.Z/(s.x+p)))return false;
     if(!s.w.high((s.left/(1-t)).h))return false;
     if(j&&t.l>0&&!s.w.low((s.pre/t).l))return false;
     if(!s.pre.cut(s.q-r)||!s.y.cut(Q-s.Z))return false;
   }
   return true;
 }
 bool link(TimeStep&s,TimeStep&b,I p){
    return b.live&&s.live&&(s.t+p).meets(b.t)&&b.q.meets(s.Z)&&b.left.meets(s.y)&&
     (s.x+p*(1-s.c)).meets(b.x)&&s.w.l<=b.w.h;
 }
 bool from(TimeStep&s,int j,I p){
   if(!j){s.sumF=0;return true;}
   I w,x,pre,t,q,h;bool old=false;
   for(int i:s.prev){
      auto&b=u[i];if(!link(b,s,p))continue;
      put(x,b.x+p*(1-b.c),old);
      put(t,b.t+p,old);put(q,b.Z,old);
      put(pre,b.pre+b.a,old);
      put(h,b.sumF+p*b.c*(b.pre+b.a)/b.Z,old);
      I d=p*b.c/(b.x+p);d.high((I(p.h)/(I(b.x.l)+p.h)).h);
      put(w,b.w/(1-d),old);old=true;
   }
   s.sumF=h;
   return old&&s.t.cut(t)&&s.q.cut(q)&&s.w.cut(w)&&s.pre.cut(pre)&&s.x.cut(x);
 }
 bool back(TimeStep&s,int j,I p){
   if(j==n){s.sumB=0;return true;}
   I w,x,y,t,q,h;bool old=false;
   for(int i:s.next){
      auto&b=u[i];if(!link(s,b,p))continue;
      put(x,b.x-p*(1-s.c),old);put(t,b.t-p,old);put(q,b.q,old);put(y,b.left,old);
      put(h,b.sumB+p*s.c*s.y/s.Z,old);
      I r=p*s.c*b.w/s.Z;put(w,b.w/(1+r),old);old=true;
   }
   s.sumB=h;
   return old&&s.t.cut(t)&&s.Z.cut(q)&&s.w.cut(w)&&s.y.cut(y)&&s.x.cut(x);
 }
 bool shape(Window&b){
   I p=b.p;
   for(int j=0;j<=n;j++)if(auto&s=u[j];s.live)s.live=trim(s,j,b)&&from(s,j,p);
   for(int j=n;j>=0;j--)if(auto&s=u[j];s.live){
     if(!(s.live=trim(s,j,b)&&back(s,j,p)))continue;
     I z=1+s.sumB-s.sumF;
     if(!z.low((b.A/b.V).l)||!s.w.cut(b.A/z)||!trim(s,j,b))s.live=false;
   }
   if(!u[n].live||!u[0].live||!b.U.cut(u[0].w)||!b.V.cut(u[n].w))return false;
   if(!b.p.cut(1-u[n].t))return false;
   I front;bool found=false;
   for(int k:u[0].next)if(link(u[0],u[k],p)){put(front,u[k].t,found);found=true;}
   if(!found||!b.p.cut(front))return false;
   std::vector<I> dv(n+1);dv[0]=sq(u[0].w-b.A)*p;
   for(int j=1;j<=n;j++)if(auto&s=u[j];s.live){
      bool any=false;
      for(int i:s.prev)if(link(u[i],s,p)){put(dv[j],dv[i],any);any=true;}
      if(!any){s.live=false;continue;}
      dv[j]=dv[j]+p*sq(s.w-b.A);
   }
   if(!u[n].live)return false;
   I w=p*b.A;
   I base=join(excessPoint(w.l)/sq(I(w.l)),excessPoint(w.h)/sq(I(w.h)))*sq(b.A);
   I extra=dv[n]*join(.5*inv(sq(1-p*b.U)),.5*inv(sq(1-p*b.V)));
   return b.X.cut(base+extra);
 }
 static I cost(const Window&b){
    I r=b.r,A=b.A,x=b.p*b.X;
    return join((1+I(r.l))*(expI(I(A.l)+x.l)-1)-A.l,
             (1+I(r.h))*(expI(I(A.h)+x.h)-1)-A.h);
 }
 static I rc(I r,I s,I K,I d){
   auto aux=[](double a){return I(a)-1+expI(I(-a));};
   I ep=expI(-s);return d*ep+K*(r*(1-ep)+join(aux(s.l),aux(s.h)));
 }
 bool front(Window&b){
   I K=b.K,d=cost(b),p=b.p,r=b.r,X=p*b.X;
   for(int j=0;j<=n;j++)if(auto&s=u[j];s.live){
      I D,V,er,el;
      bool old=false;
      for(int k:s.prev){
        auto &f=u[k];if(!link(f,s,p))continue;
        I a=f.a,q=f.q,Z=f.Z,R=f.R,g=f.g;
        I sig=expI(-f.y-X),z=q+a*sig;
        I den=join(q/Z,Column::rate(sig));
        I decay=sq(1-a)+cube(a)*(1-sig)/z;
        decay.high(1.);
        I dd=I(sq(1-a).l,decay.h)*f.preD+2*g*den*pos(R-I(0,(a*(q+a*.5)*f.preD).h));
        I F=K-(d+K*(1-r))*expI(-f.pre)*(.5-a/6+I(0,sq(a).h)/24);
        I er2=(1-a)*(f.preR-a*(q+a*.5)*f.preD)+sq(a)*F;
        I vv=f.preV+g*R-a*(1-a*.5+sq(a)/(2*Z))*f.preD;
        I el2=f.preL+sq(a)/Z*(F+(1+Z)*.5*f.preD)-(1+q)*a/(Z*q)*f.preR-g*R;
        put(D,dd,old);put(V,vv,old);put(er,er2,old);put(el,el2,old);old=true;
      }
      if((j&&!old)||!s.preD.cut(D)||!s.preR.cut(er)||!s.preV.cut(V)||
          !s.preL.cut(el)||!s.preL.cut(s.preR/s.q-s.preV)){
        s.live=false;continue;
      }
      s.R=rc(r,s.pre,K,d)+s.preR;
      if(!s.R.cut({0,(K*s.q).h})){s.live=false;continue;}
      s.d=p/(s.x+p);s.d.cut(s.a/s.Z);
      s.d.high((I(s.a.h)/(I(s.a.h)+s.q.l)).h);
      s.g=sq(p)/(s.x*(s.x+p));s.g.cut(sq(s.a)/(s.q*s.Z));
   }
   return u[0].live&&u[n].live;
 }
 struct Terms{I xi,G,T,F,tau,H,E;};
 Terms prev(const TimeStep&s,I Q){
     I del=s.d,a=s.a,q=s.q,Z=s.Z;
     auto [om,w0,w1]=coeff(a,del);
     I h=hc(Z,Q);
     I t=s.T+del*s.F/I((1-del*s.tau).l,1);
     I e=(1+Q)*((1+q)*om+q*w1)-Q-q*Z*(1+h)*w0+(1-del)*t;
     I xi=(1-a)*s.xi+s.g*pos(e);
     I h0=hc(q,Q);
     I G=s.G+a*Z*s.xi+quad(q,Z,Q,a,h0,h);
     I T=sq(1-a)*s.T+2*a*(1-a)*s.E+sq(a)*s.H+cube(a)*I(0,(s.E/Z).h);
     I F=cube(1-a)*s.F+3*a*sq(1-a)*s.T+3*sq(a)*(1-a)*s.E+cube(a)*s.H+powi(a,4)*I(0,(s.E/Z).h);
     I tau=a+(1-a)*s.tau;
     I W=del*t*del+del*s.E;
     I H=s.H+a/q+W;H.cut(h0+xi);
     I E=(1-a)*s.E+a*s.H+a*I(0,W.h);E.cut(s.left-q*H);
     return {xi,G,T,F,tau,H,E};
 }
 bool rear(Window&b){
    I p=b.p,Q=b.r+b.A,x=p*b.X;
    std::vector<Terms> y(n+1);
    for(int j=n;j>=0;j--)if(auto&s=u[j];s.live){
       Terms z{};
       bool old=false;
       for(int k:s.next){
         if(!link(s,u[k],p))continue;
         auto&w=y[k];
         put(z.xi,w.xi,old);put(z.G,w.G,old);put(z.T,w.T,old);put(z.F,w.F,old);
         put(z.tau,w.tau,old);put(z.H,w.H,old);put(z.E,w.E,old);old=true;
       }
       if((!old&&j<n)||!s.xi.cut(z.xi)||!s.G.cut(z.G)||!s.T.cut(z.T)||!s.F.cut(z.F)
        ||!s.tau.cut(z.tau)||!s.tau.high(min(s.y.h,(1-expI(-s.y-x)).h))||!s.H.cut(z.H)||!s.E.cut(z.E)){
          s.live=false;continue;
       }
       I hc0=hc(s.Z,Q);
       if(!s.H.cut(hc0+s.xi)||!s.xi.cut(s.H-hc0)||!s.E.cut(s.y-s.Z*s.H)||
          !s.T.high((s.E*s.tau).h)||!s.F.high((s.T*s.tau).h)){
         s.live=false;continue;
       }
       if(s.H.h>1.e-80&&!s.T.low((sq(s.E)/s.H.h).l)){s.live=false;continue;}
       if(s.E.h>1.e-80&&!s.F.low((sq(s.T)/s.E.h).l)){s.live=false;continue;}
       y[j]=prev(s,Q);
    }
    if(!u[0].live||!u[n].live)return false;
    auto&z=y[0];auto&t=u[0];
    I fact=I((1-t.d*t.tau).l,1),a2=t.T+t.d*t.F/fact,a3=t.F/sq(fact);
    if(!b.H.cut(z.xi/p)||!b.G.cut(z.G/p)||!b.J2.cut(a2)||!b.J3.cut(a3))return false;
    if(!t.xi.cut(hc(b.r,Q)+p*b.H-hc(t.Z,Q)-t.a/b.r-t.d*t.E-sq(t.d)*b.J2))return false;
    return true;
 }
 bool adjacent(const Window&b){
   I p=b.p,Q=b.r+b.A,C=(1+b.r)*expI(b.A+p*b.X),h=1+hc(b.r,Q)+p*b.H;
   I Ch=C*h;
   for(int j=0;j<n;j++)if(auto&s=u[j];s.live){
     bool have=false;
     I v,m,y,H,E,T,F,tau,x2;
     for(int k:s.next){
       auto&t=u[k];if(!link(s,t,p))continue;
       put(v,t.a,have);put(m,t.Z,have);put(y,t.y,have);put(H,t.H,have);
       put(E,t.E,have);put(T,t.T,have);put(F,t.F,have);put(tau,t.tau,have);put(x2,t.x,have);
       have=true;
     }
     if(!have){s.live=false;continue;}
     I beta=p/s.x,xi=p/x2;
     if(!beta.cut(s.a/s.q)||!xi.cut(v/s.Z)||!xi.high(beta.h)){s.live=false;continue;}
     Pair pair{s.q,s.Z,s.a,v,s.R,s.preD,b.K,Ch,H,E,T};
     if(!project_pair(pair,s.c,F,I(0,tau.h),beta,xi)){s.live=false;continue;}
   }
   return u[0].live&&u[n].live;
 }
 // An exact identity relative to a reference mesh. Both endpoints agree.
 bool center(Window&b){
   struct Map {
     I q,w,x,d,error,pre,post,l,r;
   };
   std::vector<Map> a(n+1);
   I p=b.p;
   auto cumulative=[](I t){return t*(.53125+t*(.6875-.21875*t));};
   auto diff=[&](I t){
      I r=.53125+(2*t+p)*.6875-(3*t*(t+p)+sq(p))*.21875;
      r.low(.53125);r.high(1.25);
      return r;
   };
   for(int j=0;j<=n;j++)if(auto&s=u[j];s.live){
     auto &v=a[j];
     I t=s.t;v.q=b.r+b.A*cumulative(t);
     I w=diff(t);v.w=b.A*w; v.x=v.q/v.w;
     v.d=join(inv((s.x+p*.5)*(v.x+p*.5)),inv(root(s.x*(s.x+p)*v.x*(v.x+p))));
     if(j<n){
       I z=t+p;
       v.error=p*((b.r/b.A+cumulative(z))*(1.375-1.3125*z)/(w*diff(z))-s.c);
     }
     bool ok=false;
     for(int i:s.prev)if(link(u[i],s,p)){
       put(v.pre,a[i].pre+p*a[i].d,ok);ok=true;
     }
     if(j>0&&!ok)s.live=false;
   }
   for(int j=n;j>=0;j--)if(auto&s=u[j];s.live){
     bool ok=false;
     for(int k:s.next)if(link(s,u[k],p)){
       put(a[j].post,a[k].post+p*a[k].d,ok);ok=true;
     }
     if(j<n&&!ok)s.live=false;
   }
   auto weight=[](I x,I y){
      return join(I(x.l)/(I(x.l)+y.h),I(x.h)/(I(x.h)+y.l));
   };
   for(int j=0;j<=n;j++)if(auto&s=u[j];s.live){
     bool ok=false;
     for(int i:s.prev)if(link(u[i],s,p)){
       put(a[j].l,a[i].l+a[i].error*weight(a[j].pre,p*a[j].d+a[j].post),ok);ok=true;
     }
     if(j&&!ok)s.live=false;
   }
   for(int j=n;j>=0;j--)if(auto&s=u[j];s.live){
     bool ok=false;auto&v=a[j];
     for(int k:s.next)if(link(s,u[k],p)){
       put(v.r,a[k].r+v.error*weight(v.post,v.pre+p*v.d),ok);ok=true;
     }
     if(j<n&&!ok){s.live=false;continue;}
     if(!s.x.cut(v.x+v.l-v.r)){s.live=false;continue;}
     I pre=v.pre,post=v.post+p*v.d;
     I la=join(2*inv(s.x+v.x),.5*(inv(s.x)+inv(v.x)));
     I h=post*v.l+pre*v.r,H=(post-la)*v.l+(pre+la)*v.r;
     if(h.mag()<3&&!s.q.cut(v.q*expI(h))){s.live=false;continue;}
     if(H.mag()<3&&!s.w.cut(v.w*expI(H))){s.live=false;continue;}
     if(!trim(s,j,b))s.live=false;
   }
   return u[n].live&&u[0].live&&b.U.cut(u[0].w)&&b.V.cut(u[n].w);
 }
 bool update(Window&b,int repeat=3){
    if(!shape(b)||!center(b)||!front(b)||!rear(b))return false;
    Point v=b.get();v[9]=u[n].preL/b.p;
    for(int i=0;i<repeat;i++)if(!contract(v,true))return false;
    if(!u[n].preL.cut(v[3]*v[9]))return false;
    v[9]=b.B;b.put(v);
    return b.order()&&adjacent(b);
 }
};
}
