#pragma once
#include "locate.hpp"
struct Traverse:Location{
 int calls=0,rich=0,maxdepth=0;
 double goal;
 Traverse(int m,double target):Location(m),goal(target){}
 void visit(Mesh mesh,int level){
  maxdepth=max(maxdepth,level);need(level<64,"traverse depth");
  ++calls;
  auto &b=mesh.z;
  if(!b.band(n,true,false))return;
  double size=max(4*b.r.wid(),b.A.wid());
  bool full=size<.002;
  int maxstep=size>.008?3:size>.002?6:size>goal?7:18;
  for(int i=0;i<maxstep;i++){
   ++iter;if(full)++rich;
   if(!mesh.step(full))return;
   if(size<=goal&&i>=6){
    if(i+1==maxstep){add(mesh);return;}
   }
  }
  size=max(4*b.r.wid(),b.A.wid());
  if(size<=goal){
   for(int i=0;i<12;i++){++iter;if(!mesh.step(true))return;}
   add(mesh);return;
  }
  if(b.A.wid()>=4*b.r.wid()){
   double h=b.A.h,m=b.A.mid();b.A.h=m;visit(mesh,level+1);b.A=I(m,h);
  }else{
   double h=b.r.h,m=b.r.mid();b.r.h=m;visit(mesh,level+1);b.r=I(m,h);
  }
  visit(std::move(mesh),level+1);
 }
 void begin(Chamber b){
  ++nodes;if(!b.band(n,true))return;
  double size=max(b.A.wid(),4*b.r.wid());
  if(size<=.04){++boxes;Mesh m(b,n);if(!m.init())return;visit(std::move(m),0);return;}
  Chamber c=b;
  if(b.A.wid()>=4*b.r.wid()){c.A.l=b.A.h=b.A.mid();}else{c.r.l=b.r.h=b.r.mid();}
  begin(b);begin(c);
 }
 void run(){begin(start(n,true));need(leaf>0,"empty location");}
};
