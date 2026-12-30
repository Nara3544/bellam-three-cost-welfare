#include "criterion.hpp"
using namespace mesh;
struct Grid{
 Test t;
 long calls[2]{},passed[2]{},boxes=0,unused=0;
 double minh=1e8,first=1e8,last=1e8;
 // First run: adjacent pair comparison at ratio .93, endpoint slopes.
 // Second run: triple comparison under the narrower ratio bound.
 bool pair(I q,I ep){
    if(!t.prepare(q,2,ep))return true;
    auto p=t.calc<0>(terms0);
    I v=t.zero(.93)+ep*p.eval(.93,0);
    if(v.l<=0||t.B.l<=0)return false;
    // Lower bound L > 1/8 by evaluating A+B(1/8) with the full remainder.
    if((t.zero(.125)+ep*p.eval(I(0,1),0)).h>=0)return false;
    minh=min(minh,v.l);
    if(q.l<=t.e.r.h){
      I w=t.zero(q)+ep*p.eval(I(0,1),0);
      if(w.h>=0)return false;
      first=min(first,-w.h);
    }
    if(q.h>=(t.e.Q-2*t.e.am).l){
      I w=t.zero(q)+ep*p.eval(I(0,1),0);
      if(w.l<=0)return false;
      last=min(last,w.l);
    }
    return true;
 }
 bool rect(I q,I ep,int depth,int pass){
    calls[pass]++;
    if(pass==0?pair(q,ep):t.check(q,ep)){passed[pass]++;return true;}
    if(depth>=17){
      printf("unresolved pass=%d ",pass);
      for(I x:{t.e.r,t.e.Q,q,ep,t.A,t.B})show(x);
      puts("");fflush(stdout);return false;
    }
    if(q.width()>ep.width()*.36){
      return rect({q.l,q.mid()},ep,depth+1,pass)&&rect({q.mid(),q.h},ep,depth+1,pass);
    }
    return rect(q,{ep.l,ep.mid()},depth+1,pass)&&rect(q,{ep.mid(),ep.h},depth+1,pass);
 }
 bool region(I r,I Q,int pass){
    I band{.06762,.06945};
    if(!narrow(r,band+.25*(Q-.64))||!narrow(Q,.64+4*(r-band))){++unused;return true;}
    I k(4.0378,4.0451),B(0,.001021);double b=.00437;
    Env &e=t.e;
    e.init(r,Q,k,B,b);
    I es=e.xi;
    require(es.h<=.029,"prior ratio bound");
    if(pass==1){
       es.h=min(es.h,(e.A/(500*r)).h);
       require(es.h<=.0181,"posterior ratio bound");
       I coeff=e.d+.5*k*pos(e.B-sq(r));
       I source=2*sq(1+es)*(coeff*e.B/(r*Q)+.5*k*e.B);
       e.P=I(0,(source/(1-es*e.B)).h);
       e.P1=pm(((3*es*source+3*es*(1+es)*e.B*e.P)/(1-e.am*es*e.B)).h);
       // All other bounds may keep the larger pre-comparison xi.
    }
    I lambda=es*(1+es);
    require(lambda.h<.03125,"series domain");
    double x=r.l;
    while(x<Q.h){
       double y=min(x+.012,Q.h);
       double ep=min(lambda.h,(I(b)/x).h);
       if(!rect({x,y},{0,ep},0,pass))return false;
       x=y;
    }
    ++boxes;
    return true;
 }
};
int main(int argc,char**argv){
  int nr=argc>1?atoi(argv[1]):28,nq=argc>2?atoi(argv[2]):64;
  require(nr>=1&&nq>=1&&nr<=1000&&nq<=1000,"grid counts");
  auto piece=[](I a,int i,int n){
    return cut(a,a.l+(I(a.h)-a.l)*I(i,i+1)/n);
  };
  Grid g;
  for(int j=0;j<2;j++){
    g.boxes=g.unused=0;
    for(int u=0;u<nr;u++)for(int w=0;w<nq;w++){
      I r=piece({.0647,.0715},u,nr),Q=piece({.6283,.6484},w,nq);
      if(!g.region(r,Q,j))return 1;
    }
    require(g.boxes+g.unused==nr*nq && g.boxes>0,"box count");
    printf("PASS %s, endpoint boxes %ld, exterior %ld, checks %ld, leaves %ld\n",j?"triples":"pairs",g.boxes,g.unused,g.calls[j],g.passed[j]);
    if(!j)printf("ratio, first and last margins %.6g %.6g %.6g\n",g.minh,g.first,g.last);
    fflush(stdout);
  }
}
