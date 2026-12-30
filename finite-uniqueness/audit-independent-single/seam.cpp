#include <cmath>
#include <cstdio>
#include <cassert>
#include <algorithm>
using namespace std;
double q[21],a[21],v[21],d;
double row(int i,double t){
 if(!i)return -d;
 double y=a[i]*(1-t);
 return row(i-1,y+t)+a[i]*t*(4.22+row(i-1,y)/(q[i-1]+y));
}
double eval(double b){
 double P=1,X=0;q[0]=.079+b*v[0];
 for(int i=1;i<=20;i++){
  double t=(i-1)/19.,w=.30+.38*t+.354*t*(1-t),s=q[i-1]-q[0];
  a[i]=w/20+b*v[i];P*=1-a[i];q[i]=q[i-1]+a[i];X+=20*(-log1p(-a[i])-a[i]);
  if(!b){
   assert(i==1||a[i]>=a[i-1]);
   assert(w>=.24&&w<=.768&&1.1*q[i-1]<=w&&w<=4.4*q[i-1]);
   assert(w-.75*s>=.27&&w-.75*s<=.47&&w-2*s>=-.5&&w-2*s<=.37);
  }
 }
 if(!b){double A=q[20]-q[0];printf("A %.12g X %.12g\n",A,X);assert(.567<=A+.0235&&A+.0235<=.582&&X<=.17);}
 d=(1+q[0])/P-1-q[20];
 return 1+q[20]-row(20,1);
}
int main(){
 double base=eval(0);printf("T %.12g\n",base);
 for(int i=0;i<8;i++){
  double s=0,n=0;
  for(int j=0;j<=20;j++){
   v[j]=j==0?1:i==0?0:i==1?-1./20:i==2?(j==20?-2:0):sin(i*j);
   n+=v[j]*v[j];s+=v[j];
  }
  printf("dir %d dQ %.9g",i,s);
  for(double h:{.0001,.00005}){
   double z=(eval(h)+eval(-h)-2*base)/(h*h*(n+s*s));printf(" %.10g",z);assert(z>1);
  }
  puts("");
 }
}
