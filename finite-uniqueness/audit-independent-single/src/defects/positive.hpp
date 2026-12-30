// Positive definiteness by interval congruence, independent of the Cholesky code.
#pragma once
#include "tape.hpp"
namespace defect_ad {
inline double pivots(Matrix M,int order){
 int n=M.size();
 std::vector<int> v(n);
 for(int i=0;i<n;i++){
  v[i]=i;
  M[i][i]=M[i][i]-2;
 }
 if(order&1)std::swap(v[0],v[1]);
 if(order&2)std::reverse(v.begin()+2,v.end());
 if(order&4)std::rotate(v.begin(),v.begin()+2,v.end());
 double gap=10000;
 for(int k=n-1;k>=0;k--){
  int p=v[k];
  gap=min(gap,M[p][p].l);
  if(gap<=0)return gap;
  for(int i=0;i<k;i++){
   int a=v[i]; I c=M[a][p]/M[p][p];
   for(int j=0;j<=i;j++){
    int b=v[j];I h=M[a][b]-(a==b?sq(M[a][p])/M[p][p]:c*M[b][p]);
    M[a][b]=h;M[b][a]=h;
   }
  }
 }
 return gap;
}
}
