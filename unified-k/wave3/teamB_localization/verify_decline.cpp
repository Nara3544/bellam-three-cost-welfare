// clang++ -std=c++17 -O3 -ffp-contract=off verify_decline.cpp && ./a.out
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
I integral(I a,I r){return a*a/4-r*a/2+r*r*logR(a,r)/2;}
bool test(I A,I r,I u,I H){
 if(u.l>A.h||u.l>=1)return true;
 I k=I(91)/20,R=r+u,t=(exp1(max(0.,(I(A.l)-u.l).l))/(1-I(u.l))).l;
 I c=(1+r)*t,d=max((sq(A)/2).l,((1+r)*(t-1)-A.h).l);
 if(d.l>=(k*r).h||u.l>(H*r).h||A.h<(H*r).l)return true;
 if(!r.l||u.h>=1)return false;
 I g=(A.h+integral(A.h,r.l)-integral(u.l,r.l)).h;
 I kl=((c+d*H)/g).l;
 if(kl.l>k.h)return true;
 I G=((c+d*H)/k).l;
 I ah=A.h,al=u.l;
 if(H.l>0)al=max(u.l,(c-1-r-(k*g-c)/H.l).l);
 al=max(al.l,(H*r).l);
 if(ah.h<al.l)return true;
 I th=((k*g+(1+r+A)*H)/((1+r)*(1+H))).h;
 I dh=min((k*r).h,((k*g-1-r-al)/(1+H)).h);
 I e=max({0.,(al-R*H+sq(u)/r).l,((G-ah)/A).l,((G-R*H+sq(u)/r)/(1+A)).l});
 I eu=(A-u).h,den=1-u-sq(u)/r;
 if(den.l>0)eu=min(eu.h,((A-R*H+sq(u)/r)/den).h);
 dh=min(dh.h,((k*(1+eu)-R*t*(1+H)/(1-u))/(R/sq(r)+eu/R)).h);
 al=max(al.l,(c-1-r-dh).l);
 e=max(e.l,((al-R*H+sq(u)/r)/(1-u)).l);
 if(e.l>eu.h)return true;
 if((R*(d/sq(r)+t*(1+H)/(1-u))+d*eu/R-k*(1+eu)).l>0)return true;
 if((R*(dh/sq(r)+th*(1+H)/(1-u)/(1+e))-kl).h<0)return true;
 I chord=H/R+sq(u)*(1+eu)/sq(r)/R-(G-R*H)/R/(r+A+1);
 if((dh*chord-t*(1+H)+H).h<0)return true;
 I start=I(3)/100*(1+r),end=I(17)/100*(1+r),gap=I(3)/20;
 for(int j=0;j<4;j++){
   d=max(d.l,(sq(r)*(kl/R-th*(1+H)/(1-u)/(1+e))).l);
   c=max(c.l,(1+r+al+d).l);
   G=max(G.l,((c+d*H)/k).l);
   kl=max(kl.l,((c+d*H)/g).l);
   if(kl.l>k.h)return true;
   al=max({al.l,(c/(k+1)).l});
 }
 for(int i=0;i<8;i++){
 I P=start+(end-start)*I(i,i+1)/8,D=r+P+gap;
 I upper=min((A-gap*pos(A-P)).h,((1+r)*(th-1)-d).h);
 if((c-1-r-upper).l>dh.h||upper.h<al.l)continue;
 if((D*P-r*(1-P)).h<=0 && (d/r/(r+P)+d*sq(u)/sq(r)/R/P+d*pos(al-(r+P)*H)/sq(r+P)-(1+H)*(th+k-(d-k*sq(P)/2)/(r+P))).l>0)continue;
 I nn=max(((P+gap)/D).l,(1-(1+eu-R*t*(1+H)/(1-u)/k)/(R/sq(r)+eu/R)/D).l);
 al=max(al.l,(c/(k+1)).l);
 bool ok=false; I ymax=1,hl=H.l;
 for(int j=0;j<5;j++){
 ymax=min(ymax.h,(1-D*(hl+c/upper.h)/k-(1-P-gap)*nn).h);
 if(ymax.h<gap.l){ok=true;break;}
 hl=max(hl.l,(logR(start,r)+logR(pos(al-start),r+start+ymax)).l);
 if(hl.l>H.h){ok=true;break;}
 }
 if(!ok)return false;
 }
 return true;
}
long long n=0;
void rec(I* x){
 ++n;if(test(x[0],x[1],x[2],x[3]))return;
 int j=0;double w=0;double wt[]={1,3,2,.22};
 for(int i=0;i<4;i++){double d=(x[i].h-x[i].l)*wt[i];if(d>w){w=d;j=i;}}
 if(w<1e-6||n>150000000){printf("stop %lld %.9g",n,w);for(int i=0;i<4;i++)printf(" %.9g",x[i].l);puts("");exit(1);}
 I a=x[j];double m=(a.l+a.h)/2;
 x[j].h=m;rec(x);x[j]={m,a.h};rec(x);x[j]=a;
}
int main(){I x[]={{.125,2},{0,4},{0,1},{0,128}};rec(x);printf("PASS %lld\n",n);}
