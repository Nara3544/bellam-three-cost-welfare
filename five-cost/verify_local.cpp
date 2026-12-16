#include <cassert>
#include <cstdint>
#include <cstdio>
#include <algorithm>
#include <array>
#include <cmath>
#ifdef NDEBUG
#error Do not disable assertions
#endif
#if __cplusplus < 202002L
#error C++20 required (signed shifts must round downward)
#endif
using namespace std;
using I=int64_t; using W=__int128;
const I B=I(1)<<40;
const int D=8;
constexpr I LIMIT=I(1)<<59;
I narrow(W x) {assert(-LIMIT<=x&&x<=LIMIT);return I(x);}
struct A{
 I l,h;
 A(I x=0):l(narrow(W(x)*B)),h(l){}
 A(W x,W y):l(narrow(x)),h(narrow(y)){assert(x<=y);}
};
A operator+(A a,A b){return A(a.l+b.l,a.h+b.h);}
A operator-(A a,A b){return A(a.l-b.h,a.h-b.l);}
A operator-(A a){return A(-a.h,-a.l);}
A operator*(A a,A b){
 if(a.l>=0&&b.l>=0)return A((W(a.l)*b.l)>>40, (W(a.h)*b.h+(B-1))>>40);
 W e=W(a.l)*b.l,f=W(a.l)*b.h,g=W(a.h)*b.l,h=W(a.h)*b.h;
 return A(min(min(e,f),min(g,h))>>40,(max(max(e,f),max(g,h))+(B-1))>>40);
}
A inv(A a){assert(a.l>0);return A((W(B)*B)/a.h,(W(B)*B+a.l-1)/a.l);}
A operator/(A a,A b){return a*inv(b);}
using Box=array<A,D>;
const A K(B*48/10,(B*490502+99999)/100000);
struct Model{
 A a[4],r[3],P[4],Y[4],s,Ri[3],b[4],G[4][4],H[4][4],J[4][4];
 A d,q,U[4],dDot[4];
 Model(const Box &x){
  s=x[4];A u=1-s, p=1, pr=s, acc=0,dd=0;
  for(int i=0;i<4;i++){
   a[i]=x[i];if(i){r[i-1]=x[i+4];Ri[i-1]=inv(r[i-1]);pr=pr+u*(1-r[i-1]);u=u*r[i-1];}
   p=p*(1-a[i]);P[i]=p;Y[i]=u;b[i]=a[i]*u;U[i]=pr+acc;
   acc=acc+b[i];dd=dd+a[i]*(inv(p)-u);
  }
  d=dd;q=p;
  for(int j=0;j<4;j++)for(int i=j+1;i<4;i++){
   A h=1, gap=1-r[i-1];
   for(int l=i-1;l>j;l--){
    gap=(1-r[l-1])+r[l-1]*(a[l]+(1-a[l])*gap);h=h*(1-a[l]);
   }
   H[i][j]=h; G[i][j]=Y[j]*gap; J[i][j]=Y[i]*h;
  }
  A sum=0; dDot[3]=acc/(1-s);
  for(int m=2;m>=0;m--){sum=sum+b[m+1];dDot[m]=-sum*Ri[m];}
 }
 bool regular(){
  for(int i=1;i<4;i++){
   A x=i==3?A(0):b[i],p=1,loss=0;
   for(int j=i-1;j>=0;j--){
    A g=G[i][j]+H[i][j]*x;
    loss=loss+p*a[j]*a[j]*g/U[j];p=p*(1-a[j]);
   }
   if((d-K*(U[i]+x)*loss).l<=0)return false;
  }
  return true;
 }
 A rec(int i,A x,const array<A,4>& dx,array<A,4>& dn){
  A E=U[i]+x, iv=inv(E),num=-d;
  array<A,4> der,dden;
  for(int m=0;m<4;m++){
   der[m]=-dDot[m];dden[m]=dx[m];
   if(m==3)dden[m]=dden[m]+(1-U[i])/(1-s);else if(i>m){A tmp=-Y[i];for(int h=m+1;h<i;h++)tmp=tmp+b[h];dden[m]=dden[m]+tmp*Ri[m];}
  }
  for(int j=0;j<i;j++){
   A g=G[i][j]+H[i][j]*x, y=a[j]*H[i][j]*(Y[i]-x);
   array<A,4> dg,dy,nj;
   for(int m=0;m<4;m++){
    A yr=m==3?-Y[i]/(1-s):i>m?Y[i]*Ri[m]:A(0);
    dy[m]=a[j]*H[i][j]*(yr-dx[m]);
    dg[m]=H[i][j]*dx[m]+(m==3?-G[i][j]/(1-s):j>m?G[i][j]*Ri[m]:i>m?-J[i][j]*Ri[m]:A(0));
   }
   A n=rec(j,y,dy,nj);
   num=num+a[j]*g*n;
   for(int m=0;m<4;m++)der[m]=der[m]+a[j]*(dg[m]*n+g*nj[m]);
  }
  A val=num*iv;
  for(int m=0;m<4;m++)dn[m]=(der[m]-val*dden[m])*iv;
  A n=K+val;
  return A(max(I(0),n.l),max(I(0),n.h));
 }
 int check(){
  if((K*s-d).h<0)return 1;
  if(!regular())return -1;
  A S=0;array<A,4> delta{};
  for(int i=0;i<4;i++){
   array<A,4> dn,zero{}; A n=rec(i,0,zero,dn);
   S=S+b[i]*n;
   for(int m=0;m<4;m++)delta[m]=delta[m]+b[i]*(dn[m]+(m==3?-n/(1-s):i>m?n*Ri[m]:A(0)));
  }
  if((q*S).h<B)return 2;
  for(int m=0;m<3;m++){if(delta[m].l<=0&&(delta[3].l<=0||s.h>=B/8))return -2-m;}
  return 3;
 }
};
I leaves[5]={}, calls=0,fail[6]={}; int md=0;
void go(Box b,int dep){
 ++calls;md=max(md,dep);
 int c=Model(b).check();
 if(c>0){++leaves[c];return;}
 fail[-c]++;
 if(dep>=45){
  for(auto x:b)printf("[%f,%f] ",double(x.l)/B,double(x.h)/B);
  printf("reason %d\n",c); exit(1);
 }
 int j=0;I score=0;
 for(int i=0;i<8;i++){
  I v=(b[i].h-b[i].l)*(i==4?3:i<4?2:1);if(v>score){score=v;j=i;}
 }
 Box b1=b;I mid=(b[j].l+b[j].h)/2;b[j].h=mid;b1[j].l=mid;
 go(b,dep+1);go(b1,dep+1);
}
int main(){
 Box b;
 for(int i=0;i<8;i++)b[i]=i<5?A(B/16,B*(i==0||i==4?2:3)/16):A(B*63/64,B);
 go(b,0);
 printf("%ld calls %d depth\n",calls,md);
 for(auto z:leaves){printf(" %ld",z);}puts(""); for(auto z:fail){printf(" %ld",z);}puts("");
}
