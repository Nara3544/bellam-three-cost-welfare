#include "wide/pair.hpp"
using namespace wide;
using Small=std::array<std::array<I,4>,4>;
bool strict(Small h){
 for(int i=0;i<4;i++){
   if(h[i][i].l<=0)return false;
   for(int j=i+1;j<4;j++){
     I w=h[i][j]/h[i][i];
     for(int k=j;k<4;k++)h[j][k]=h[j][k]-w*h[i][k];
   }
 }
 return true;
}
bool test(const Matrix&h){
 Small raw;
 for(int i=0;i<4;i++)for(int j=i;j<4;j++)raw[i][j]=h[i][j].range();
 if(strict(raw))return true;
 double t[4][4]={},d[4][4]={};
 for(int i=0;i<4;i++)for(int j=0;j<4;j++)d[i][j]=h[i][j].c.mid();
 for(int i=0;i<4;i++){
   if(d[i][i]<=0)return false;
   t[i][i]=1;
   for(int k=i-1;k>=0;k--){
     double v=0;for(int j=k+1;j<=i;j++)v-=d[k][j]*t[i][j];
     t[i][k]=v/d[k][k];
   }
   for(int j=i+1;j<4;j++)for(int k=j;k<4;k++)d[j][k]-=d[i][j]*d[i][k]/d[i][i];
 }
 Matrix w;
 for(int i=0;i<4;i++)for(int j=0;j<4;j++){
   w[i][j]=h[i][j];for(int k=0;k<i;k++)w[i][j]=w[i][j]+h[k][j]*t[i][k];
 }
 for(int i=0;i<4;i++)for(int j=i;j<4;j++){
   A x=w[i][j];for(int k=0;k<j;k++)x=x+w[i][k]*t[j][k];
   raw[i][j]=x.range();
 }
 return strict(raw);
}
long long count0=0,pass=0,killed=0,tst=0;int dep0=0;
using Box=std::array<I,4>;
bool narrow(Box&z){
 auto&[r,B,a,b]=z;
 if(!a.high(b.h)||!b.low(a.l))return false;
 if(!b.high((I(31)/100).h))return false;
 for(int t=0;t<2;t++){
   I A=B+a+b;
   double mn=max({(I(7)/20).l,(I(63)/200+.5*r).l,(I(27)/100+I(73)/100*r).l});
   if(A.h<mn)return false;
   if(!B.low((I(mn)-a-b).l)||!a.low((I(mn)-B-b).l)||!b.low((I(mn)-B-a).l))return false;
   if((excess(a)+excess(b)).l>(I(37)/500).h)return false;
   if((B+ell(a)+ell(b)).l>(I(11)/10).h)return false;
   if(!B.high((I(11)/10-ell(a)-ell(b)).h))return false;
   I T=expI(B)/((1-a)*(1-b))-1;
   if(((1+I(r.h))*T-B.l-a.l-b.l-I(109)/25*r.h).l>0)return false;
   if(!a.high(b.h)||!b.low(a.l))return false;
 }
 return true;
}
void dfs(Box z,int dep=0){
 ++count0;dep0=max(dep0,dep);
 if(!narrow(z)){killed++;return;}
 auto [r,B,a,b]=z;
 double S=r.l+B.l;
 double scores[4]={r.wid()/r.l,B.wid()/S,a.wid()/min(.5,S+a.l*.6),b.wid()/min(.48,S+a.l*.7)};
 int axis=std::max_element(scores,scores+4)-scores;
 if(scores[axis]<.30){
   tst++;
   bool ok=true;
   Data d(A(r,0),A(B,1),A(a,2),A(b,3));
   for(int k=0;k<2&&ok;k++){
     Pair p(d,k?I(403)/100:I(109)/25);
     ok=test(p.form(false))&&test(p.form(true));
   }
   if(ok){pass++;return;}
 }
 if(dep>=50){for(auto&v:z)v.print();puts("");std::fflush(stdout);fail("pair");}
 I h=z[axis];
 z[axis]={h.l,h.mid()};dfs(z,dep+1);
 z[axis]={h.mid(),h.h};dfs(z,dep+1);
}
int main(){
 envcheck();
 need(2*excess(.25).l>(I(37)/500).h,"upper first width");
 for(int j=0;j<6;j++){
   auto knot=[](int i){return i==0?(I(9)/500).l:i==6?41./128:(.02+.05*i);};
   dfs({I(knot(j),knot(j+1)),I(0,(I(11)/10).h),I(0,.25),I(0,(I(31)/100).h)});
   printf("band %d nodes %lld kept %lld tests %lld excluded %lld depth %d\n",j+1,count0,pass,tst,killed,dep0);
   std::fflush(stdout);
 }
 need(count0+6==2*(pass+killed),"split");
 printf("PASS two final widths K=403/100 and 109/25 major and beta=1/4 nodes %lld kept %lld tests %lld excluded %lld depth %d\n",count0,pass,tst,killed,dep0);
}
