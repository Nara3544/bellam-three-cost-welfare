// Small reverse-over-forward differentiator with unary, linear, product,
// and 3-argument jet instructions. All coefficients are interval-valued.
#pragma once
#include "quadrature.hpp"
namespace defect_ad {
using Matrix=std::vector<Vec>;
struct Tape{
 enum Kind{INPUT,LINEAR,TIMES,UNARY,INTEGRAL};
 struct Op {
  I val;
  Kind kind;
  int x=0,y=0,z=0;
  I f{},g{};
  int ref=0; I adj{};
 };
 std::vector<Op> ops;
 std::vector<J> special;
 int save(Op op){ops.push_back(op);return int(ops.size())-1;}
 int input(I x){return save({x,INPUT});}
 int linear(int x,int y,I f=1.,I g=1.){return save({f*value(x)+g*value(y),LINEAR,x,y,0,f,g});}
 int times(int x,int y){return save({value(x)*value(y),TIMES,x,y,0,value(y),value(x)});}
 int unary(int x,I val,I df,I ddf){return save({val,UNARY,x,0,0,df,ddf});}
 int integral(int x,int y,int z,const J&j){
  special.push_back(j);return save({j.v,INTEGRAL,x,y,z,0,0,int(special.size())-1});
 }
 I& value(int i){return ops[i].val;}
 void reverse(){
  ops.back().adj=1;
  for(int k=int(ops.size())-1;k>=0;k--){
   const auto&o=ops[k];auto x=o.x,y=o.y;
   if(o.kind==INPUT)continue;
   auto add=[&](int j,I a){ops[j].adj=ops[j].adj+a*o.adj;};
   if(o.kind==INTEGRAL){auto &g=special[o.ref].g;add(x,g[0]);add(y,g[1]);add(o.z,g[2]);}
   else{add(x,o.f);if(o.kind!=UNARY)add(y,o.g);}
  }
 }
 // Multiple independent leaves with the same tangent component are
 // represented using linear gates, so input jets are standard basis vectors.
 Matrix hessian(int n){
  reverse();
  Vec dx(ops.size()),dj(dx);
  Matrix H(n,Vec(n));
  for(int p=0;p<n;p++){
   std::fill(dx.begin(),dx.end(),I(0));std::fill(dj.begin(),dj.end(),I(0));dx[p]=1;
   for(int k=n;k<int(ops.size());k++){
    auto &o=ops[k];int x=o.x,y=o.y;
    if(o.kind==LINEAR||o.kind==TIMES)dx[k]=dx[x]*o.f+dx[y]*o.g;
    else if(o.kind==UNARY)dx[k]=dx[x]*o.f;
    else if(o.kind==INTEGRAL){
     auto &u=special[o.ref];dx[k]=dx[x]*u.g[0]+dx[y]*u.g[1]+dx[o.z]*u.g[2];
    }
   }
   for(int k=int(ops.size())-1;k>=n;k--){
    auto &o=ops[k];int x=o.x,y=o.y;
    if(o.kind==LINEAR||o.kind==TIMES){
     dj[x]=dj[x]+dj[k]*o.f;dj[y]=dj[y]+dj[k]*o.g;
     if(o.kind==TIMES){dj[x]=dj[x]+o.adj*dx[y];dj[y]=dj[y]+o.adj*dx[x];}
    }else if(o.kind==UNARY){
     dj[x]=dj[x]+dj[k]*o.f+o.adj*dx[x]*o.g;
    }else if(o.kind==INTEGRAL){
     auto &u=special[o.ref];int keys[3]={x,y,o.z};
     for(int a=0;a<3;a++){
      I m=0;
      for(int b=0;b<3;b++)m=m+u.h[max(a,b)][min(a,b)]*dx[keys[b]];
      dj[keys[a]]=dj[keys[a]]+dj[k]*u.g[a]+o.adj*m;
     }
    }
   }
   for(int j=0;j<n;j++)H[p][j]=dj[j];
  }
  for(int i=0;i<n;i++)for(int j=0;j<i;j++){
   H[i][j]=cap(H[i][j],H[j][i]);H[j][i]=H[i][j];
  }
  return H;
 }
};
}
