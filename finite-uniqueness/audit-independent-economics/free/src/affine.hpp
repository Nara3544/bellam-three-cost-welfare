#pragma once
#include "arithmetic.hpp"
namespace cert {
// c+sum_j b[j] x_j+e.  t is a separate enclosure of the increment from c.
struct AF {
 I c,e,t;
 static inline thread_local int n=0;
 static inline thread_local std::vector<I> domain;
 std::vector<I> b;
 AF(I v=0):c(v){}
 AF(double v):c(v){}
 static void setup(int dim){n=dim;domain.assign(n,I(0));}
 static AF var(I x,int id){
    AF f(x.mid());domain[id]=x-f.c;f.b.assign(n,0);f.b[id]=1;
    f.t=domain[id];return f;
 }
 static AF slack(I val){
    AF f(val.mid());f.e=f.t=val-f.c;return f;
 }
 I range() const{return c+t;}
 AF& clip(I range0){
    I v=cut(t,range0-c);
    if(!v.empty())t=v;
    return *this;
 }
 AF& sharp(){
    I y=e;
    if(!b.empty())for(int j=0;j<n;++j)y+=b[j]*domain[j];
    t=cut(t,y);
    require(!t.empty(),"empty affine");
    return *this;
 }
 void scalar(I d){
    if(!b.empty())for(I &x:b)x*=d;
    e*=d;
 }
};
inline std::vector<I> sumv(const std::vector<I>&x,const std::vector<I>&y,I p,I q){
 if(x.empty()&&y.empty())return {};
 int n=AF::n;std::vector<I> r(n);
 if(x.empty())for(int j=0;j<n;j++)r[j]=q*y[j];
 else if(y.empty())for(int j=0;j<n;j++)r[j]=p*x[j];
 else for(int j=0;j<n;j++)r[j]=p*x[j]+q*y[j];
 return r;
}
inline AF operator+(AF a, const AF&b){
 a.c+=b.c;a.t+=b.t;a.e+=b.e;
 if(a.b.empty())a.b=b.b;
 else if(!b.b.empty())for(int j=0;j<AF::n;j++)a.b[j]+=b.b[j];
 return a;
}
inline AF operator-(AF a, const AF&b){
 a.c-=b.c;a.t-=b.t;a.e-=b.e;
 if(!b.b.empty()){
   if(a.b.empty())a.b.assign(AF::n,0);
   for(int j=0;j<AF::n;j++)a.b[j]-=b.b[j];
 }
 return a;
}
inline AF operator-(AF a){
 a.c=-a.c;a.t=-a.t;a.e=-a.e;for(I& y:a.b)y=-y;
 return a;
}
inline AF operator*(const AF&a,const AF&b){
 AF z(a.c*b.c);
 z.b=sumv(a.b,b.b,b.c,a.c);
 z.e=a.c*b.e+b.c*a.e+a.t*b.t;
 z.t=cut(a.c*b.t+b.c*a.t+a.t*b.t,a.range()*b.range()-z.c);
 return z;
}
inline AF operator/(const AF&a,const AF&b){
 I w=inv(b.c);
 AF z(a.c*w);
 z.b=sumv(a.b,b.b,w,-z.c*w);
 z.t=cut((a.t-z.c*b.t)/b.range(),a.range()/b.range()-z.c);
 z.e=(a.e-z.c*b.e-z.t*b.t)*w;
 return z;
}
inline AF sq(const AF&a){
 AF z=a;z.c=sq(a.c);z.t=cut(2*a.c*a.t+sq(a.t),sq(a.range())-z.c);z.scalar(2*a.c);z.e+=sq(a.t);return z;
}
inline AF ax(const AF&a){
 AF z=a;z.c=expi(a.c);z.t=z.c*(expi(a.t)-1);z.scalar(z.c);z.e+=z.c*sq(a.t)*.5*expi(hull(I(0),a.t));return z;
}
inline AF alg(const AF&a){
 AF z=a;z.c=logi(a.c);z.t=logi(1+a.t/a.c);z.scalar(inv(a.c));z.e-=.5*sq(a.t)/sq(hull(a.c,a.range()));return z;
}
inline AF rescal(const AF&a,I c,I slope,I quadratic,I range){
 AF z=a;z.c=c;z.scalar(slope);z.e+=quadratic*sq(a.t);z.t=range-c;return z;
}
struct Inverter{
 int m;
 std::vector<AF> f;
 std::vector<I> diffe;
 bool end_drift=true;
 std::vector<std::vector<double>> A;
 bool fit(){
   m=f.size();
   if(m!=AF::n)return false;
   A.assign(m,std::vector<double>(2*m));
   for(int i=0;i<m;i++){
      if(f[i].b.empty())return false;
      for(int j=0;j<m;j++)A[i][j]=f[i].b[j].mid();
      A[i][m+i]=1;
   }
   for(int j=0;j<m;j++){
     int r=j;for(int i=j+1;i<m;i++)if(std::abs(A[i][j])>std::abs(A[r][j]))r=i;
     if(std::abs(A[r][j])<1e-12)return false;
     if(j!=r)std::swap(A[r],A[j]);
     double s=1/A[j][j];for(int i=j;i<2*m;i++)A[j][i]*=s;
     for(int i=0;i<m;i++)if(i!=j){
        double y=A[i][j];
        for(int k=j+1;k<2*m;k++)A[i][k]-=y*A[j][k];
     }
   }
   return true;
 }
 AF linear(const std::vector<double>&weights)const {
    AF y; y.b.assign(m,0);
    for(int i=0;i<m;i++){
       I w=weights[i];y.c+=w*f[i].c;y.e+=w*f[i].e;
       for(int j=0;j<m;j++)y.b[j]+=w*f[i].b[j];
    }
    if(!diffe.empty()){
       I tw=end_drift?weights[m-1]:0;
       for(int i=int(diffe.size())-1;i>=0;i--){
          tw-=weights[3+i];y.e+=tw*diffe[i];
       }
    }
    return y;
 }
 I bound(int id)const{
    std::vector<double> w(A[id].begin()+m,A[id].end());
    AF u=linear(w);
    I y=-u.c-u.e;
    for(int i=0;i<m;i++)y+=(I(id==i?1:0)-u.b[i])*AF::domain[i];
    return y;
 }
};
}
