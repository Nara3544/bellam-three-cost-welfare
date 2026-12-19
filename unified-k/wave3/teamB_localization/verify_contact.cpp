// clang++ -std=c++17 -O3 -ffp-contract=off verify_contact.cpp && ./a.out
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
I mn(I a,I b){return {min(a.l,b.l),min(a.h,b.h)};}
I mx(I a,I b){return {max(a.l,b.l),max(a.h,b.h)};}
bool test(I p,I Q,I b,I gap){
 I K=I(91)/20,L=K+1,A=1-b,a=4*p,C=1/sq(sq(1-p)),z=A*a-gap;
 if(C.l>(L*z).h||Q.h<=(C*69/200).l)return true;
 I d0=C-1-z,h=mx(d0/(L*Q-1),1-A/Q),mu=(1-Q)*h;
 I H(0),E(0),first(0);
 for(int j=0;j<6;j++){
  h=mx(h,(d0+mu)/(K*Q));
  if(h.l>=b.h||h.l>=(I(1)/5).h)return true;
  I D=1-mu+z-5*C/(8*L)-C/(L*a);
  if(D.h<=0)return true;
  I den=I(b.h)-I(mu.l);
  if(den.h<=0)return true;
  I factor=C/Q*(1+pos((1-Q)*h)/I(den.h));
  I rem=L-factor;
  if(rem.h<=0)return true;
  H=(factor+C/I(D.h))/I(rem.h);
  E=z-Q*h*H;
  if(E.h<=0)return true;
  I B=h*C*(1+H)/(K*I(E.h));
  if(B.l>0.25)return true;
  I rad=1-4*B;
  I root=I(hi(sqrt(max(0.,rad.h))));
  if((2*h/(1+root)).l>b.h)return true;
  first=2*h/(1+root);
  if(first.l>b.h)return true;
  mu=(1-Q)*I(first.l);
 }
 I R=Q*b/A,ratio=I(a.h)/(I(R.l)+I(a.h));
 I G=z+ratio*(gap+4*A*a*a/39);
 I mid((mu.l+((1-Q)*b).h)/2);
 I N=K*pos(1-(Q*h+mu)/I(b.h))/Q;
 if(mid.l>0)N=mn(N,K*pos(1-mn((Q*h+mid)/I(b.h),(Q*h+mu)*(1-Q)/mid))/Q);
 I excess=pos(1-I(first.l)/I(b.h));
 N=mn(N,K*pos(1-h/I(b.h)+(1-Q)*excess/(2*Q)));
 I odds(((1-Q)/Q).h);
 if(first.l>0&&odds.l>0)
    N=mn(N,K*pos(1-h/I(b.h)+pos(b/I(first.l)-1)*sq(pos(odds-h/I(b.h)))/(4*odds)));
 I Z(max(z.l,(C/L).l));
 I D=1-mu+3*Z/8-Z/a;
 if(D.h<=0)return true;
 I W=Z/I(D.h);
 auto done=[&](){return (C+(d0+mu)*W).l>(K*G+N*(1-Q)*pos(z-Q*first*W)).h;};
 if(done())return true;
 I base((b-mu).h);
 if(base.l<=0)return false;
 for(double shift:{0.,.015625,.03125,.0625,.125}){
    I M=base+shift;
    double rt=lo(sqrt(lo(sqrt((1+Z/M).l))));
    I V=4*(I(rt)-1);
    W=mx(W,V+shift*sq(V)/I(z.h)-A*gap/sq(M));
    I s=sq(I(shift))/(base+2*shift);
    I alt=1+Z/(base+s);
    W=mx(W,4*(I(lo(sqrt(lo(sqrt(alt.l)))))-1)-A*gap/sq(M));
    if(done())return true;
 }
 W=I(W.l);
 I W0=W;
 I deep((1-mu+z).h);
 if(deep.l<=0)return true;
 I B((b-mu).h), nb=mn(L,K*pos(1-(Q*h+mu)/I(b.h))/Q);
 if(nb.h<=0)return true;
 I J=pos(C+(d0+mu)*W-K*G);
 for(int i=0;i<8;i++){
   I deficit=pos(C+(d0+mu)*W-N*(1-Q)*pos(z-Q*first*W)-K*z);
   W=I(max(W.l,(W0+deficit/(K*deep)).l));
   J=mx(J,(1-Q)*pos(h)*C*(1+H)/Q);
   H=I(max(H.l,(W+J/(B*I(nb.h))).l));
   E=z-Q*(I(h.l)*H+pos(first-I(h.l))*W);
   if(E.h<=0)return true;
   I rho=(pos(h)+pos(first-pos(h))/L)*C*(1+H)/(K*I(E.h));
   I rat=pos(h)*C*(1+H)/(K*I(E.h));
   if(rat.l>0.25||rho.l>=1)return true;
   I root=I(hi(sqrt(max(0.,(1-4*rat).h))));
   first=I(max(first.l,(2*h/(1+root)).l));
   first=I(max(first.l,(h/(1-I(rho.l))).l));
   if(first.l>b.h)return true;
   if(h.l>0 && rat.l>0){
     I loss=I(b.h)*pos(1-2*I(lo(sqrt(rat.l))));
     I hu=K*z/(4*pos(h)*C)-1;
     if(hu.h<=0)return true;
     I y=4*pos(h)*C*(1+1/I(hu.h))/(K*Q);
     if(y.l>0){
       I u=pos((1-Q)-Q*loss/I(y.l));
       if((first+u*I(y.l)).l>b.h)return true;
       mu=I(max(mu.l,((1-Q)*first+sq(u)*I(y.l)/2).l));
     }
   }
   mu=I(max(mu.l,((1-Q)*first).l));
   h=I(max(h.l,((d0+mu)/(K*Q)).l));
   if(h.l>=b.h)return true;
   I need=pos(C+(d0+mu)*W-K*G);
   I available=K*(1-Q)*pos(z-Q*first*W);
   I room=available-Q*need;
   if(room.h<=0&&need.l>0)return true;
   if(available.h>0&&need.l>0){
     I frac=1-Q*need/I(available.h);
     if(frac.h<=0)return true;
     I mean=(Q*h+(1-Q)*first)/I(frac.h);
     if(mean.l>b.h)return true;
     mu=I(max(mu.l,((1-Q)*mean).l));
   }
   N=mn(N,K*pos(1-(Q*h+mu)/I(b.h))/Q);
   if(done())return true;
 }
 return false;
}
long long n;
void run(I *x){
 ++n;
 if(test(x[0],x[1],x[2],x[3]))return;
 int i=0;double w=0,scale[]={5,1,2,2};
 for(int j=0;j<4;j++)if((x[j].h-x[j].l)*scale[j]>w)i=j,w=(x[j].h-x[j].l)*scale[j];
 if(w<1e-6){for(int j=0;j<4;j++)printf("%.10f ",x[j].l);puts(" unresolved");exit(1);}
 I old=x[i];double m=(old.l+old.h)/2;
 x[i].h=m;run(x);x[i]={m,old.h};run(x);x[i]=old;
}
int main(){I x[]={{.046875,.25},{.75,1},{0,.296875},{0,1}};run(x);printf("PASS %lld\n",n);}
