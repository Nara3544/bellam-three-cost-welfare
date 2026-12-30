#pragma once
#include "interval.hpp"
// A finite test staircase. Objective T_K given by initial M and its successive increments.
inline I witness(int n,I K){
 I r=I(.06778)+I(.155)/n,A=I(.57235)-I(.46)/n;
 Vec a(n);I p=1,q=r;
 for(int i=0;i<n;i++){
  I t=(I(i)+.5)/n;
  a[i]=A*(.57+.86*t)/n;
  need(a[i].l>0&&a[i].h<1,"witness width");p=p*(1-a[i]);q=q+a[i];
 }
 I C=(1+r)/p,d=C-1-q,U=d,M=K-d/r,D=0,root=C;
 q=r;
 for(I u:a){
  root=root-u*M;
  I Z=q+u;
  M=M+u*(U/q-.5*u*D)/Z;
  I x(0,u.h),X=U-x*(q+x*.5)*D;
  U=(1-u)*(U-u*(q+u*.5)*D)+u*Z*K;
  D=sq(1-u)*D+sq(u)*(2*Z*X/cube(q+x)+x*D/(q+x));
  q=Z;
 }
 return root;
}
inline I capK(int n){
 I top=I(4.55)+1.e-10;
 double u=top.h;
 if(n>=9){
  double a=4.,b=(I(4.038)+4.2/I(n)).h;
  for(int i=0;i<21;i++){
   double c=(a+b)*.5;
   if(witness(n,c).h<0)b=c;else a=c;
  }
  if(b<u&&witness(n,b).h<0)u=b;
 }
 return I(.5,u);
}

#include <functional>
// witness hazards and final s rounded from minimizers_k3_9.json, minimizers_k10_12.json.
// No optimality assumed. Test the threshold tree by the original recursion with all branches.
inline I short_trial(int n,I K){
 std::vector<int> v;
 if(n==7)v={47607,59843,69200,76062,81346,85765,89806,83320};
 if(n==8)v={41180,51168,59139,65154,69787,73562,76852,79919,80788};
 if(n==9)v={36252,44539,51384,56700,60838,64180,67020,69564,71969,78814};
 need(n+1==(int)v.size(),"dimension");
 I s=I(v.back())/1000000,r=s/(1-s),P=1;
 Vec a(n),q(n+1);q[0]=r;
 for(int i=0;i<n;i++){a[i]=I(v[i])/1000000;P=P*(1-a[i]);q[i+1]=q[i]+a[i];}
 I d=(1+r)/P-1-q[n];
 std::function<I(int,I)> row=[&](int i,I t)->I{
  if(i==0)return -d;
  I b=a[i-1],x=b*(1-t);
  return row(i-1,t+x)+b*t*(K+row(i-1,x)/(q[i-1]+x));
 };
 return 1+q[n]-row(n,1);
}
