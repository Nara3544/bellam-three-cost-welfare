// clang++ -std=c++17 -O3 -ffp-contract=off verify_terminal_two.cpp && ./a.out
#include <cmath>
#include <algorithm>
#include <cstdio>
#include <cstdlib>
using namespace std;
double lo(double x){return x-(fabs(x)*0x1p-51+0x1p-1000);}
double hi(double x){return x+(fabs(x)*0x1p-51+0x1p-1000);}
struct I{
 double l,h;
 I(double v):l(v),h(v){}
 I(double a,double b):l(a),h(b){}
};
I operator+(I a,I b){return {lo(a.l+b.l),hi(a.h+b.h)};}
I operator-(I a,I b){return {lo(a.l-b.h),hi(a.h-b.l)};}
I operator*(I a,I b){
 if(a.l>=0&&b.l>=0)return {lo(a.l*b.l),hi(a.h*b.h)};
 return {lo(min({a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h})),hi(max({a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h}))};
}
I operator/(I a,I b){if(!(b.l>0))abort();return a*I(lo(1/b.h),hi(1/b.l));}
I exp1(I x){I s=1;for(int i=10;i;i--)s=1+x*s/i;return s;}
I sq(I a){return a*a;}
I pos(I a){return {max(0.,a.l),max(0.,a.h)};}
I logR(I a,I r){
 auto logBound=[](double x){
 int k;double f=frexp(1+x,&k)*2;--k;
 double z=(f-1)/(f+1),t=z*z,s=0;
 for(int i=23;i>0;i-=2)s=1./i+t*s;
 return 2*z*s+k*0.6931471805599453;
 };
 return {logBound(a.l/r.h)-1e-10,logBound(a.h/r.l)+1e-10};
}
bool check(I t,I x,I a,I b){
 I k=I(91)/20,Z=t+(a+b)*x;
 if(a.l>=1||b.l>=1||x.h<=0)return true;
 I inv=(exp1(t.l)/(1-I(a.l))/(1-I(b.l))).l;
 if(inv.l>((1+k)*Z).h||inv.l>(1+Z+k*(1-x)).h)return true;
 if(inv.l>((1+k)*x*(1-b)).h)return true;
 if(Z.l<=0||!x.l||x.h>=1||a.h>=1||b.h>=1)return false;
 I D=1-x+t,E=D+a*x;
 I Q=pos(1-t/x).l;
 I H=(logR(t,1-x)+a*x/D+b*x/E).l;
 I C=(inv/x).l;
 I N=max((inv/Z).l,(1+(1+H)*(C/(1-b)-1)).l);
 I top=(k+1).h;
 if(N.l>top.h)return true;
 I p=(x*pos(k-Q*N)/E).h;
 I n=max(0.,(1+(1+H)*(C/(1-a)-1)-b*p).l);
 I slope=min(1.,((C/(1-a)-1)/(C/(1-b)-1)).l);
 I n0=1+slope*(N-1)-b*p;
 n=max(n.l,n0.l);
 I gap=inv-N*b*x-n0*(t+a*x);
 if(gap.l>0)n=max(n.l,(n0+slope*gap/(b*x+slope*(t+a*x))).l);
 if(n.l>top.h)return true;
 I J=n+H-x*pos(k-Q*n)/D;
 I L=N+H-(1-a)*p;
 return (J.l>0&&L.l>0)||(a*J+b*L).l>0;
}
long long n=0;
void rec(I* x){
 ++n;if(check(x[0],x[1],x[2],x[3]))return;
 int j=0;double w=0;
 for(int i=0;i<4;i++){double d=(x[i].h-x[i].l)*(i==1?4:1);if(d>w){w=d;j=i;}}
 if(w<1e-6||n>50000000){printf("stop %lld %.9g",n,w);for(int i=0;i<4;i++)printf(" %.9g",x[i].l);puts("");exit(1);}
 I a=x[j];double m=(a.l+a.h)/2;
 x[j].h=m;rec(x);x[j]={m,a.h};rec(x);x[j]=a;
}
int main(){I x[]={{0,4},{0,1},{0,1},{0,1}};rec(x);printf("PASS %lld\n",n);}
