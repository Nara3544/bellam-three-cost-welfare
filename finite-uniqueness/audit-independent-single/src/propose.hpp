// Only proposes a trial. No mathematical claim depends on the convergence,
// rounding, initial point or accuracy of the optimizer.
#pragma once
#include "polynomial.hpp"
#include <numeric>
#include <deque>

using Guess=std::vector<double>;
struct Trial {
 int m,it=0;
 Guess z;
 double K,G,loss;
 Trial(int m_):m(m_),z(m+1){
  z[0]=.0678725052+.149/m;
  double A=.572488235-.476/m;
  for(int i=1;i<=m;i++){
   double x=(i-.5)/m;
   z[i]=.29+.85*x-.45*x*x;
  }
  double w=A/std::accumulate(z.begin()+1,z.end(),0.);
  for(int i=1;i<=m;i++)z[i]*=w;
  K=4.037878172+3.57/m;
  G=.634-0.8/m;
 }
 static double dot(const Guess&a,const Guess&b){
  return std::inner_product(a.begin(),a.end(),b.begin(),0.);
 }
 static Guess& add(Guess&a,double w,const Guess&b){
  for(size_t i=0;i<a.size();i++)a[i]+=w*b[i];
  return a;
 }
 static double norm(const Guess&a){
  int m=int(a.size())-1;
  double mean=std::accumulate(a.begin()+1,a.end(),0.)/m;
  double s=a[0]*a[0]+mean*mean;
  for(int i=1;i<=m;i++){double d=a[i]-mean;s+=d*d;}
  return std::sqrt(s);
 }
 Guess metric(const Guess&g)const{
  double avg=0,w=0;
  Guess s(m+1);
  for(int i=1;i<=m;i++){
   double v=m*z[i];
   s[i]=v*v/4.58;
   w+=s[i];avg+=s[i]*g[i];
  }
  double a=avg/w;
  double dr=(.0265+.075/m)*g[0]+.025*a;
  double dA=.025*g[0]+(.125-.21/m)*a;
  s[0]=dr;
  for(int i=1;i<=m;i++)s[i]*=g[i]-a+dA/w;
  return s;
 }
 struct Side {Guess s,y;double w=0,coef=0;};
 void solve(int maximum=44){
  double rel=z[1]/z[0];
  int d=std::max(6,int(std::ceil(-38/std::log(1.25*rel/(1+rel)))));
  Polys<double> p(m,d);
  std::deque<Side> hist;
  double best=1;
  Guess bestx,oldx,oldg;
  double bestK=0,bestG=0;int besti=0;
  for(int turn=0;turn<maximum;turn++){
   p.z=z;p.prepare();p.forward(K);p.backward(K);
   double step=p.T/p.G;
   G=p.G;K+=step;
   if(std::abs(step)>5.e-12){p.forward(K);p.backward(K);}
   double e=norm(p.grad);
   if(e<best){best=e;bestx=z;bestK=K;bestG=G;besti=turn;}
   if(e<2.e-15+2.e-16*m||turn>besti+4)break;
   if(turn){
    Side s{add(oldx,-1.,z),add(oldg,-1.,p.grad)};
    s.w=dot(s.s,s.y);
    if(s.w>0.){
     if(hist.size()>=10)hist.pop_front();
     hist.push_back(std::move(s));
    }
   }
   Guess dir=p.grad;
   for(auto p=hist.rbegin();p!=hist.rend();++p){
    p->coef=dot(p->s,dir)/p->w;
    add(dir,-p->coef,p->y);
   }
   dir=metric(dir);
   for(auto&b:hist)add(dir,b.coef-dot(b.y,dir)/b.w,b.s);
   oldx=z;oldg=p.grad;
   add(z,-1,dir);
  }
  z=bestx;K=bestK;G=bestG;loss=best;it=besti;
 }
};
