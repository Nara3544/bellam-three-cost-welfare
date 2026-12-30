#pragma once
#include "local.hpp"
#include "newton.hpp"
#include <chrono>
#include <string>
namespace cert {
struct CellItem {Box box;int depth;};
struct Count{
 long split=0,stage[16]{},fail=0;int depth=0;
 int m,verbosity=0;long nodes=0,flow=0,newton=0;
 long retries=0;
 Target tgt;
 std::vector<CellItem> todo;
 std::chrono::steady_clock::time_point birth;
 explicit Count(int n,double er=.0005,double eq=.002,double ea=.03,double ek=.01):m(n),tgt(n,er,eq,ea,ek){
   birth=std::chrono::steady_clock::now();
 }
 double elapsed()const{return std::chrono::duration<double>(std::chrono::steady_clock::now()-birth).count();}
 bool fast(Flow &b){
   if(!b.order()||!b.mass()||!b.moments())return false;
   I r=b.r,Q=b.Q,K=b.k,C=b.C,h=b.h,d=b.d,x=b.a[0];
   I z=b.q[1],M1=b.M[1];
   // independent first-rank equality
   I rhs=K*(1+M1)-C*h*z/((1+r)*(1-x))-d*z*M1/sq(z-x*b.maxsup(z));
   if(!narrow(b.a[0],rhs*sq(r)/d-r)||!narrow(b.d,rhs*sq(r)/z))return false;
   I a=b.a[0];
   auto u=b.obj(0,r,a,z);auto [Z,D,del]=zw(u,Q,C*h,K);
   I j0=(K-d/r)*(1+b.M[0])-C*h*r/(1+r);
   I c=cut(Z-a*D/z,(1-a/z)*Z+a/z*del);
   if(!narrow(j0,a*c/sq(r)))return false;
   if(c.l>0&&!narrow(b.a[0],j0*sq(r)/c))return false;
   if(!narrow(b.f[0],j0*r/b.theta(r)))return false;
   Contrast cn;
   if(!cn.get(b))return false;
   I jm=K-cn.diff-(C-1)*h;
   I p=b.q[m-1],am=b.a[m-1],pm=b.P[m-1];
   I cc=C*h/(1-am)+b.R[m-1]/(p*Q)-am*pm/(2*Q);
   if(!narrow(jm,cc*am))return false;
   if(cc.l>0&&!narrow(b.a[m-1],jm/cc))return false;
   if(!narrow(b.f[m],jm*Q/b.theta(Q)))return false;
   if(!narrow(b.h,(K-cn.diff-jm)/(C-1)))return false;
   return true;
 }
 void stat(bool done=false){
    printf("%s m=%d n=%ld depth=%d split=%ld fail=%ld flow=%ld newton=%ld stages",done?(fail?"FAIL":"PASS"):"progress",m,nodes,depth,split,fail,flow,newton);
    for(int j=0;j<12;j++)printf(" %ld",stage[j]);
    printf(" subdivisionsAfterWideInterval=%ld time=%.3f\n",retries,elapsed());fflush(stdout);
 }
 int check(Box &B){
    auto [r,Q]=B;
    I A=Q-r,K=tgt.cap.h;
    if(A.l>1||A.h<.25)return 1;
    if(A.l<.20||Q.width()>.021)return 0;
    Domain D(r,Q,K,m);
    if(!cap(D))return 2;
    I x=Xmax(D);
    bool valid=D.Q.subset({.40,.89})&&D.beta.l>=1.019&&D.J.l>=.97&&D.r.l>=.022;
    if(!valid||x.h>=xdef(.36).l)return 0;
    Metric met(D,.36);
    I xc=coarseX(A,m);
    I extra=D.C0*D.H*sq(xc)*.5+D.K*max(0.,met.lower)*power(D.A,3)/sq(I(m));
    I ip=imetric(D,r,Q,10);
    if((D.F+extra+met.factor*sq(ip)/m).l>0)return 3;
    if(Q.width()>.008)return 0;
    ClockMetric mm(D);
    if(!mm.init())return 4;
    Flow f(m);
    if(!f.init(mm))return 4;
    // Initial arithmetic state.
    if(!fast(f))return 5;
    if(Q.width()>.0042)return 0;
    int n=(Q.width()>.0011?1:Q.width()>.0006?2:3);
    if(m>=25)n=1;
    int nstep=Q.width()>.0023?3:Q.width()>.0011?5:9;
    if(m>=25)nstep=5;
    flow++;
    for(int t=0;t<nstep;t++){
      int detail=t<3?1:n;
      if(!f.pass(detail))return 6;
      if(!fast(f))return 6;
      if(tgt.covers(f))return 10;
    }
    if(Q.width()>.0023&&m<18)return 0;

    int steps=10;
    for(int j=0;j<steps;j++){
       double before=f.a[0].width()+f.a[m/2].width()+f.a.back().width()+f.r.width()+f.Q.width();
       newton++;
       TaylorFlux tf(f);
       if(!tf.refine(0))return 7;
       if(tgt.covers(f))return 10;
       if(!f.pass(1))return 8;
       if(tgt.covers(f))return 10;
       double after=f.a[0].width()+f.a[m/2].width()+f.a.back().width()+f.r.width()+f.Q.width();
       if(j>=1&&after>.96*before)break;
    }
    B={f.r,f.Q};
    if(max(B.Q.width(),B.r.width()*2)<.00045&&m<=20){
       for(int j=0;j<18;j++){
          if(!f.pass(5))return 9;
          if(j>=2){
             ++newton;TaylorFlux tf(f);
             if(!tf.refine(0))return 9;
          }
          if(tgt.covers(f))return 10;
       }
       B={f.r,f.Q};
    }

    return 0;
 }
 bool run(int part,int total,long limit){
    require(part>=0&&part<total,"parts");
    // full coarse box, slice r through outward calculations
    I lo=.01+(I(.38)-.01)*part/total,hi=.01+(I(.38)-.01)*(part+1)/total;
    todo.push_back({{{max(.01,lo.l),min(.38,hi.h)},{.33,1.35}},0});
    auto last=elapsed();
    while(!todo.empty()){
       if(++nodes>limit){++fail;break;}
       if(elapsed()-last>12){
         stat();
         last=elapsed();
       }
       auto [b,d]=todo.back();todo.pop_back();depth=max(depth,d);
       int v=0;
       try{v=check(b);}
       catch(const std::overflow_error &){throw;}
       catch(const std::runtime_error &ex){
          ++retries; if(verbosity>1||d>39)printf("retry %s %.8f %.8f\n",ex.what(),b.r.l,b.Q.l);
       }
       if(v){stage[v]++;continue;}
       if(d>=42||max(b.Q.width(),b.r.width())<1.e-8){
          if(fail++<4){printf("unresolved ");show(b.r);show(b.Q);puts("");fflush(stdout);}
          if(fail>=4)break;
          continue;
       }
       ++split;
       auto [a,c]=divide(b,2.);
       todo.push_back({a,d+1});todo.push_back({c,d+1});
    }
    if(!fail)require(nodes==2*split+1 && todo.empty(),"cover accounting");
    stat(true);
    return fail==0;
 }
};
}
