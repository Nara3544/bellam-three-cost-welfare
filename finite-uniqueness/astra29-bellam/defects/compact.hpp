// Evaluation of exact formulas in Z=q+a and t=a/Z.
#pragma once
#include "dual.hpp"
namespace moment_ad {
#include <collected.inc>
struct Collected {
 Mat R{},S{},E{},F{},T{};
 explicit Collected(I q,I a){
  I z=q+a,t=a/z;
  I zz[maxZ-minZ+1],tt[maxT+1],w[maxInv+1];
  zz[-minZ]=1;
  for(int j=1;j<=maxZ;j++)zz[j-minZ]=zz[j-minZ-1]*z;
  for(int j=-1;j>=minZ;j--)zz[j-minZ]=zz[j-minZ+1]/z;
  tt[0]=1;for(int j=1;j<=maxT;j++)tt[j]=tt[j-1]*t;
  w[0]=1;for(int j=1;j<=maxInv;j++)w[j]=w[j-1]/(1-t);
  I table[maxZ-minZ+1][maxT+1][maxInv+1];
  for(int i=0;i<=maxZ-minZ;i++)for(int j=0;j<=maxT;j++)
   for(int k=0;k<=maxInv;k++)table[i][j][k]=zz[i]*tt[j]*w[k];
  Mat *dest[]={&R,&S,&E,&F,&T};
  for(auto &c:coeff){
   I &x=(*dest[c[0]])[c[1]][c[2]];
   x=x+c[6]*table[c[3]-minZ][c[4]][c[5]];
  }
 }
};
}
