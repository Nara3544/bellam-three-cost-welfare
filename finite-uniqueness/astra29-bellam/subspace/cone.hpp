#pragma once
#include "affine.hpp"
namespace fixed {
// Eliminate the three groups of endpoint choices before subdividing the two-dimensional cone.
struct Low {
 double h,pos,neg,f;
 double lower(double x,double y,double z,bool sign)const {
    return lo_sum(lo_sum(lo_mul(h,x),lo_mul(f,z)),lo_mul(sign?pos:neg,y));
 }
};
struct Group {
  Low t[16];
  int n;
  // Center the four common slopes before forgetting their correlations in this group.
  void init(Form&base,const Form *a,int k){
     n=k;
     Form g=a[0];
     g.h.c=g.e.c=g.f.c=0.;g.h.error=g.e.error=g.f.error=0.;
     for(auto *z:{&g.h,&g.e,&g.f})for(I&v:z->v)v=v.mid();
     base=base+g;
     for(int i=0;i<k;i++){
        Form z=a[i]-g;
        z.h.check();z.e.check();z.f.check();
        I h=z.h.bound(),e=z.e.bound(),f=z.f.bound();
        t[i]={h.l,e.l,-e.h,f.l};
     }
  }
  double value(double x,double y,double z,bool sign)const {
    double l=t[0].lower(x,y,z,sign);
    for(int i=1;i<n;i++)l=min(l,t[i].lower(x,y,z,sign));
    return l;
  }
};
struct Cone {
  Form b;
  Group p,k,t;

  void init(Form center,const Form *a,int na,const Form *c,int nc,const Form *d,int nd) {
    b=center;
    p.init(b,a,na);k.init(b,c,nc);t.init(b,d,nd);
    b.h.check();b.e.check();b.f.check();
  }
  double lower(double x,double y,double z,bool sign)const {
     double v=sign?y:-y;
     I z0=I(b.h.c)*x+I(b.e.c)*v+I(b.f.c)*z;
     I r=I(b.h.error)*x+I(b.e.error)*y+I(b.f.error)*z;
     double l=lo_sum(z0.l,-r.h);
     l=lo_sum(l,p.value(x,y,z,sign));
     l=lo_sum(l,k.value(x,y,z,sign));
     l=lo_sum(l,t.value(x,y,z,sign));
     for(int i=0;i<4;++i)l=lo_sum(l,-(I(b.h.v[i])*x+I(b.e.v[i])*v+I(b.f.v[i])*z).mag());
     return l;
  }
  bool wedge(double a,double b0,double c,double d,bool sign,int depth)const {
     if(lower(a*c,a*d+b0*c,b0*d,sign)>0.)return true;
     if(depth<=0)return false;
     double x=a+c,y=b0+d;
     if(lower(x*x,2*x*y,y*y,sign)<=0.)return false;
     return wedge(a,b0,x,y,sign,depth-1)&&wedge(x,y,c,d,sign,depth-1);
  }
  bool pass(int limit) const {
    double h=lower(1,0,0,true),f=lower(0,0,1,true);
    if(!(h>0.&&f>0.))return false;
    double e=min(lower(0,1,0,true),lower(0,1,0,false));
    if(e>=0.||lo_mul(h,f)>hi_mul(e,e))return true;
    return wedge(1,0,0,1,true,limit)&&wedge(1,0,0,1,false,limit);
  }
};
}

