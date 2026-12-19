// clang++ -std=c++17 -O3 -ffp-contract=off verify_two_live.cpp && ./a.out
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
I pos(I a){return {max(0.,a.l),max(0.,a.h)};}
I sq(I a){return a*a;}
bool test(I a,I b,I y,I x,I Q){
 if(x.l>y.h)return true;
 I k=I(91)/20,V=1-y,U=1-(1-a)*x;
 I c=(I(1)/(1-a.l)/(1-b.l)).l;
 I A=(a*y).h,B=(b*x).h,z=A+B;
 if(((1+k)*z-c).h<0||((1+k)*Q-1).h<=0)return true;
 // C-1-a-b = a^2/(1-a)+b^2/(1-b)+ab/((1-a)(1-b))
 I d0=(sq(a.l)/(1-a.l)+sq(b.l)/(1-b.l)+I(a.l)*b.l*c+a.l*V+b.l*(1-x)).l;
 I denominator=(1+k)*Q.h-1;
 if(denominator.l<=0)return false;
 I mu=(d0*(1-Q.h)/denominator).l;
 I d=(d0+mu).l,E=(V-mu).h,D=(1-x+A-mu).h;
 if((k*Q*V-d).h<=0||E.h<=0||D.h<=0)return true;
 I n=(1+k).h,N=n;
 if(Q.l>0&&V.l>0)n=min(n.h,((k-(k*mu+d)/V.h)/Q.l).h);
 // D=U+a(y-x)-mu
 if(Q.l>0&&U.l>0)N=min(N.h,((k+(k*(a*(y-x)-mu)-d)/U)/Q.l).h);
 if(n.h<=0||N.h<=0||(A*n+B*N-c).h<0)return true;
 I first=max(0.,(c-B*N).l);
 I rhs=c/Q.h+c/D+first*pos(1/E-1/D);
 I coeff=1+k-c/Q.h;
 if(coeff.h<=0)return true;
 return (coeff*k*z-d*rhs).h<0;
}
long long count_nodes=0;
void rec(I* t){
 ++count_nodes;
 if(test(t[0],t[1],t[2],t[3],t[4]))return;
 double w=0;int j=0;
 for(int i=0;i<5;i++){double z=(t[i].h-t[i].l)*(i==4?.35:1);if(z>w){w=z;j=i;}}
 if(w<1e-6||count_nodes>200000000){printf("stop %lld",count_nodes);for(int i=0;i<5;i++)printf(" %.9f",t[i].l);puts("");exit(1);}
 I r=t[j];double m=(r.l+r.h)/2;t[j].h=m;rec(t);t[j]={m,r.h};rec(t);t[j]=r;
}
int main(){I t[]={{0,.875},{0,.875},{0,1},{0,1},{0,1}};rec(t);printf("PASS %lld\n",count_nodes);}
