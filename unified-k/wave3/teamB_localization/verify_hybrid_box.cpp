// clang++ -std=c++17 -O3 -ffp-contract=off verify_hybrid_box.cpp && ./a.out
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
bool test(I A,I r,I u,I P,I b){
 if(u.l>P.h||P.l+b.l>A.h||u.l>=1||b.l>=1)return true;
 P.l=max(P.l,u.l);P.h=min(P.h,hi(A.h-b.l));u.h=min(u.h,P.h);b.h=min(b.h,hi(A.h-P.l));
 I k=I(91)/20,R=r+u,D=r+P,U=D+b,T=pos(A-P-b);
 // Two distinguished cells and the minimum feasible activation gap.
 I inv=(exp1(max(0.,(A.l-I(u.l)-b.l).l))/((1-I(u.l))*(1-I(b.l)))).l;
 I d=max((sq(A)/2/k).l,(((1+r)*(inv-1)-max(A.l,hi(u.l+b.l)))/k).l);
 if(d.l>=r.h)return true;
 if(r.l<=0||u.h>=1||b.h>=1)return false;
 I y=(1+r+A)/k;
 I M=logR(T,U),m=(I(T.h)-U.l*logR(T.h,U.l)).h;
 I W=pos((1+I(U.h))*logR(T.l,U.h)-T.l).l;
 if(T.h>1)W=0;
 // Upper gain integral, subtracting the b-cell error and its effect downstream.
 I g=(A.h+integral(A.h,r.l)-integral(u.l,r.l)-sq(I(b.l))*(1-sq(r.h/(r.h+I(P.l))))/4).h;
 g=(g-sq(b)*M/2).h;
 I L=max((u/r+logR(pos(A-u),R)).l,(u/r+logR(pos(P-u),R)+b/D+M).l);
 if((y+(1+L)*d).l>g.h)return true;
 L=L+pos(y+(1+L)*d-A)/(r+A);L=L.l;
 I h=min((A/r).h,((g-y)/d-1).h);
 if(h.h<L.l)return true;
 // Iterate scalar implications of first-hazard stationarity.
 I Z=(g+sq(g-d)/(4*d)).h;
 I e=pos(A-R*h+sq(u)/r).l;
 d=max(d.l,(sq(r)*(1/R-Z/((1+r)*(1-u)*(1+e)))).l);
 for(int rep=0;rep<4;rep++){
  h=min(h.h,((g-y)/d-1).h);
  if(h.h<L.l)return true;
  Z=min(Z.h,((2*d*h+d-g).h<=0?(g+(g-d*(1+h))*h):(g+sq(g-d)/(4*d))).h);
  e=pos(A-R*h+sq(u)/r).l;
  d=max(d.l,(sq(r)*(1/R-Z/((1+r)*(1-u)*(1+e)))).l);
 }
 I eu=(A-u-R*logR(pos(A-u),R)).h;
 if((R*(d/sq(r)+(1+L)*(d+y)/((1+r)*(1-u)))+d*eu/R-1-eu).l>0)return true;
 I dh=min(r.h,((g-y)/(1+L)).h);
 if(d.l>dh.h)return true;
 dh=min(dh.h,((1+eu-R*(1+L)*(d+y)/((1+r)*(1-u)))/(R/sq(r)+eu/R)).h);
 if(d.l>dh.h)return true;
 // Two late tests, then reject infeasible hazard and radial rows.
 I f=pos(1-P),N=pos(1-dh/D).l;
 I p=((P+f*dh/D)/D).h;
 auto late=[&](I val){return ((1+L)*(val+y)/(1-b)+f*(1-val/D)*W-(P+f*val/D)/D*(1+(1+b)*m)).l>0;};
 if(late(d)&&late(dh))return true;
 I z=N-pos((sq(A)/2-d)/(r+A))-T*p;
 if((L/k+N-p+z*I(max(0.,M.l),h.h)).l>0)return true;
 if(((1+L)*(d+y)/(1-b)+f*N*W-p*(1+(1+b)*m)).l>0)return true;
 I excess=pos((g-y)/(1+L)-(((1+r)*(inv-1)-A)/k))/((1+r)*inv/k);
 I w=min({(M+excess/sq(U)+integral(T.h,U.l)/U).h,(h-u/r-logR(pos(P-u),R)-b/D).h,(T/U).h});
 if(((d+y)*(1+L)/(1-b)-L/k-1-(sq(P)/2-d)/D-w-b*p*m+f*N*pos(w-m)).l>0)return true;
 I slope=1/R-u*u/r/R+1/(r+A),J=slope-u*u*(1+g)/(r*r*R)+A/(R*(r+A));
 I v=1+h,zz=(g-y)*J,yy=A/(k*(1+r)),lhs=(g-y)*(slope-1/(1+r))-1/k;
 if(zz.l>0&&((zz.l>=(yy*v*v).h&&(lhs-zz/v-yy*v).h<0)||lhs.h<0||sq(I(lhs.h)).h<(4*zz*yy).l))return true;
 // Early and middle tests with the covariance loss.
 if(P.h<1){
  I loss=pos(D*(P-u)-R*(1-P+u))*P/(1-P+u);
  if(loss.h>=d.l)return false;
  d=I(d.l)-loss;
  I X=logR(P,r);
  if(d.l>=(sq(P)/2).h&&(d/r/D+P/(2*D)-Z/(1+r)-(1+h)*(1-(d-P*P/2)/D)).l>0)return true;
  if(d.l>=(sq(P)/2).h&&(d*sq(u)/sq(r)/R+d*P/r/D+D*X-P-P*(Z/(1+r)+(1+h)*(1-(d-P*P/2)/D))).l>0)return true;
  I F=sq(I(P.l))/(r.h*sq(I(r.h)+P.l))+2*(logR(P.l,r.h)-I(P.l)/(I(r.h)+P.l));
  I add=pos(u*(u/(r*R)+1/sq(r)-(1-u)/sq(R))-sq(u)/r/sq(R)-2*(logR(u,r)-u/R));
  if((d*(F+add+P*b*W/sq(D))-(1+A-r*L)*2*(I(P.h)-I(r.l)*logR(P.h,r.l))-(1+m)*b*P/D).l>0)return true;
 }
 return false;
}
long long n=0;
void rec(I* x){
 ++n;
 if(test(x[0],x[1],x[2],x[3],x[4]))return;
 double wt[]={1,3,2,2,1.5};int j=0; double maxw=0;
 for(int i=0;i<5;i++){double d=wt[i]*(x[i].h-x[i].l);if(d>maxw){j=i;maxw=d;}}
 if(maxw<1e-5||n>500000000){printf("stop %lld %.8g ",n,maxw);for(int i=0;i<5;i++)printf("%.9g ",x[i].l);puts("");exit(1);}
 I orig=x[j];double mid=(orig.l+orig.h)/2;
 x[j].h=mid;rec(x);x[j]={mid,orig.h};rec(x);x[j]=orig;
}
int main(){
 for(int i=0;i<16;++i){
  I x[]={{.25+i*0.109375,.25+(i+1)*0.109375},{0,4},{0,1},{0,2},{0,1}};
  rec(x);
  printf("slice %d cumulative %lld\n",i,n);
 }
 printf("PASS %lld\n",n);
}
