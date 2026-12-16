#include <cassert>
#include <cstdint>
#include <cstdio>
#include <algorithm>
#include <array>
#include <cstdlib>
#ifdef NDEBUG
#error Do not disable assertions
#endif
#if __cplusplus < 202002L
#error C++20 required (signed shifts must round downward)
#endif
using namespace std;
using I=int64_t; using W=__int128;
// Closed interval endpoints are integer multiples of 2^-40.
// Each product uses 128 bits and narrows only after a bounds check.
const I B=I(1)<<40;
const int D=12;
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
const A K(B*4620/1000,(B*462573+99999)/100000);
// Zero-based positive nodes. U[i] denotes D_i in the note; b[i] denotes W_i.
struct Model{
 A a[6],r[5],P[6],Y[6],s,b[6],G[6][6],H[6][6];
 A d,q,U[6],dDot[5];
 Model(const Box &x){
  s=x[6];A u=1-s, p=1, pr=s, acc=0,dd=0;
  for(int i=0;i<6;i++){
   a[i]=x[i];if(i){r[i-1]=x[i+6];pr=pr+u*(1-r[i-1]);u=u*r[i-1];}
   p=p*(1-a[i]);P[i]=p;Y[i]=u;b[i]=a[i]*u;U[i]=pr+acc;
   acc=acc+b[i];dd=dd+a[i]*(inv(p)-u);
  }
  d=dd;q=p;
  for(int j=0;j<5;j++)for(int i=j+1;i<6;i++){
   A h=1, gap=1-r[i-1];
   for(int l=i-1;l>j;l--){
    gap=(1-r[l-1])+r[l-1]*(a[l]+(1-a[l])*gap);h=h*(1-a[l]);
   }
   H[i][j]=h; G[i][j]=Y[j]*gap;
  }
  A sum=0;
  for(int m=4;m>=0;m--){sum=sum+b[m+1];dDot[m]=m==0?A(B*9/16,B*9/16)*b[0]-A(B*7/16,B*7/16)*sum:-sum;}
 }
 bool regular(){
  for(int i=1;i<6;i++){
   A x=i==5?A(0):b[i],p=1,loss=0;
   for(int j=i-1;j>=0;j--){
    A g=G[i][j]+H[i][j]*x;
    loss=loss+p*a[j]*a[j]*g/U[j];p=p*(1-a[j]);
   }
   if((d-K*(U[i]+x)*loss).l<=0)return false;
  }
  return true;
 }

 // Per direction m: eta = x' - l_i x; V = n' + l_i n.
 A rec(int i,A x,const array<A,5>& eta,array<A,5>& V){
  A E=U[i]+x, iv=inv(E),num=-d;
  array<A,5> der,dden,log;
  for(int m=0;m<5;m++){
   A alpha=m==0?A(B*9/16,B*9/16):A(0);log[m]=(i>m?1:0)-alpha;
   der[m]=-dDot[m];dden[m]=eta[m]-log[m];
   if(i>m){for(int h=0;h<=m;h++)dden[m]=dden[m]-b[h];}
  }
  for(int j=0;j<i;j++){
   A g=G[i][j]+H[i][j]*x, u=H[i][j]*(Y[i]-x), y=a[j]*u;
   array<A,5> dg,dy,nj;
   for(int m=0;m<5;m++){
    dg[m]=H[i][j]*eta[m]-(i>m&&j<=m?u:A(0));
    dy[m]=-a[j]*dg[m];
   }
   // Here dy is the child relative derivative, not its plain derivative.
   A n=rec(j,y,dy,nj);
   num=num+a[j]*g*n;
   for(int m=0;m<5;m++)der[m]=der[m]+a[j]*(dg[m]*n+g*nj[m]);
  }
  A val=num*iv;
  for(int m=0;m<5;m++)V[m]=log[m]*K+(der[m]-val*dden[m])*iv;
  A n=K+val;
  // Intersect values with [0,infinity) on the closed active set.
  return A(max(I(0),n.l),max(I(0),n.h));
 }
 int check(){
  if((K*s-d).h<0)return 1;
  if(!regular())return -1;
  A S=0;array<A,5> delta{};
  for(int i=0;i<6;i++){
   array<A,5> dn,zero{}; A n=rec(i,0,zero,dn);
   S=S+b[i]*n;
   for(int m=0;m<5;m++)delta[m]=delta[m]+b[i]*dn[m];
  }
  if((q*S).h<B)return 2;
  for(int m=0;m<5;m++)if(delta[m].l<=0)return -2-m;
  return 3;
 }
};
I leaves[5]={}, calls=0,fail[7]={}; int md=0;
void go(Box b,int dep){
 ++calls;md=max(md,dep);
 int c=Model(b).check();
 if(c>0){++leaves[c];return;}
 fail[-c]++;
 if(!(calls%100000)) { fprintf(stderr,"calls %ld depth %d fail=[%ld,%ld,%ld,%ld,%ld,%ld] current %d\n",calls,md,fail[1],fail[2],fail[3],fail[4],fail[5],fail[6],c); for(auto x:b)fprintf(stderr,"[%f,%f] ",double(x.l)/B,double(x.h)/B);fputs("\n",stderr); }
 if(dep>=58){
  for(auto x:b)printf("[%f,%f] ",double(x.l)/B,double(x.h)/B);
  printf("reason %d\n",c); exit(1);
 }
 int j=0;I score=0;
 for(int i=0;i<12;i++){
  I v=(b[i].h-b[i].l)*(i==0?4:i==6?2:i==1?3:1);if(v>score){score=v;j=i;}
 }
 Box b1=b;I mid=(b[j].l+b[j].h)/2;b[j].h=mid;b1[j].l=mid;
 go(b,dep+1);go(b1,dep+1);
}
int main(){
 Box b;
 int lo[7]={10,12,14,16,18,18,17},hi[7]={22,26,30,32,34,36,32};
 for(int i=0;i<12;i++)b[i]=i<7?A(B*lo[i]/256,B*hi[i]/256):A(B*63/64,B);
 go(b,0);
 printf("%ld calls %d depth\n",calls,md);
 for(auto z:leaves){printf(" %ld",z);}puts(""); for(auto z:fail){printf(" %ld",z);}puts("");
}
