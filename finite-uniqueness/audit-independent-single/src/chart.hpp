#pragma once
#include "interval.hpp"
// Absolute inverse-width differences b_i and normalized differences c_i=q_i b_i.
// X_i=q_{i-1}/a_i.  Indices in the code start at 0.
struct Chart {
 int n;
 Vec X,c;
 explicit Chart(int m):n(m),X(n,I(.01,1.e6)),c(n-1,I(0,1)){}
 bool refine(const Vec& a,const Vec& q,Vec& b){
  for(int i=0;i<n;i++){
   if(!X[i].cut(q[i]/a[i]))return false;
   if(i<n-1&&(!b[i].cut(c[i]/q[i+1])||!c[i].cut(b[i]*q[i+1])))return false;
  }
  return true;
 }
};
