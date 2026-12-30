#pragma once
#include "uniform.hpp"
#include "projected.hpp"
#include "cover.hpp"
struct Profile {
 // alpha(r,A,q)= min_l(c_l+b_l p)
 static constexpr double M[]={0.,.25,.5,1.,1.5,2.,2.5,3.,4.,5.};
 static constexpr int k=sizeof(M)/sizeof(double);
 double off[k]{};
 I allc{.5};double floor1=1;int hits=0;
 void add(Grid&g){
  int n=g.count;
  I b=g.bd.bet;
  std::vector<I> shape(n,I(1,1));std::vector<bool> live(n);
  for(int i=0;i<n;i++){
   auto&o=g.s[i];I q=o.q,u=o.a,Z=g.after(q,u),v=g.bd.step(Z,g.r,g.A),E=g.after(Z,v);
   auto l=g.measure(i,E,g.endcell(E.h));
   Pair z{q,Z,u,v,o.U,o.D,g.K,g.Ch,l.h,l.m,l.t2};
   I c(0,1);
   if(!project_pair(z,c,l.t3,I(0,l.tau),b,b))c=I(0,1);
   allc=hull(allc,c);
   I d((I(c.l)/(1+b)).l,c.h);
   for(int j=i;j<=o.end;j++){
    shape[j]=live[j]?hull(shape[j],d):d;
    live[j]=true;
   }
  }
  I done=0,v=1;
  for(int i=0;i<n;i++){
   I ratio=logI(I(g.g[i+1])/g.g[i]);
   v=v*expI(-I(shape[i].h)*ratio);
   I length=pospart(I(min(g.g[i+1],g.Q.l))-max(g.g[i],g.r.h));
   done=done+length*v;
  }
  ++hits;floor1=min(floor1,done.l);
  Vec left(n),right(n);
  I f=0;
  for(int i=0;i<n;i++){
   I ratio=logI(I(g.g[i+1])/g.g[i]);
   f=expI(I(shape[i].h)*ratio)*(f+g.width(i));
   left[i]=f;
  }
  I h=0;
  for(int i=n-1;i>=0;i--){
   I ratio=logI(I(g.g[i+1])/g.g[i]);
   // A partial cell need not have the full attenuation. Bound its
   // contribution by its length and the continuation by h at its right.
   right[i]=h+g.width(i);
   h=h*expI(-I(shape[i].l)*ratio)+g.width(i);
  }
  for(int i=0;i<n;i++){
   I q=g.s[i].q,p=pospart(q-g.r),upper=(left[i]+right[i])/(1-(1+b)*g.bd.L/(2*g.bd.N));
   for(int j=0;j<k;j++)off[j]=max(off[j],(upper-p*M[j]).h);
  }
 }
 void print(){allc.print("c");printf(" m*a1 >~ %.9g boxes %d caps (intercept,slope)",floor1,hits);for(int i=0;i<k;i++)printf(" +(%.6f,%g)",off[i],M[i]);puts("");}
};

inline bool trim(I&r, I&A,const Cover&c){
 for(int j=0;j<2;j++)for(size_t i=0;i<c.lines.size();i++){
  double k=Cover::M[i];I v=c.lines[i];
  if(!A.cut(v+k*r))return false;
  if(k>0&&!r.cut((A-v)/k))return false;
  if(k<0&&!r.cut((v-A)/(-k)))return false;
 }
 return true;
}
inline Bound profile(Bound b,I K,int div,int count,const Cover&c){
 Profile p;
 auto slab=[&](I a,int i){return cap(a,a.l+(I(a.h)-a.l)*I(i,i+1)/count);};
 for(int i=0;i<count;i++)for(int j=0;j<count;j++){
  I r=slab(b.r,i),A=slab(b.A,j);if(!trim(r,A,c))continue;
  Grid g(b,r,A,K,div,0);
  g.second();g.prefix();p.add(g);
 }
 p.print();
 need(p.hits>0 && (6*p.allc).l>1 && (6*p.allc).h<5,"normalized differences");
 need((5*I(p.floor1)).l>1 && (5*I(p.off[0])).h<4 && (5*I(p.off[Profile::k-1])).h<2 && (2*b.A).l>1,"shape bounds");
 for(int j=0;j<Profile::k;j++){
  double a=p.off[j],m=Profile::M[j];
  b.lines.push_back({a,m});
  need(b.amax.high(((a+m*b.A)/b.N).h),"alpha");
  need(b.bet.high((I(a)/b.r/b.N).h),"beta");
  need(b.sek.high(((a+.5*m*b.A)/b.N).h),"S2");
 }
 return b;
}
