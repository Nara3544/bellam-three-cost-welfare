// clang++ -std=c++17 -O3 -ffp-contract=off verify_five_harmonic.cpp && ./a.out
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
// n(exp(log(1+t/d)/n)-1), positive-series lower bound.
I product5(I t,I d){
 I v=t/(2*d+t),s=2*v*(1+sq(v)/3+sq(sq(v))/5+sq(sq(v))*sq(v)/7);
 I x=s/5;
 return s*(1+x/2+sq(x)/6+sq(x)*x/24);
}
bool test(I p,I Q,I b,I gap){
 I K=I(568)/125,L=K+1,A=1-b,a=5*p,C=1/(sq(sq(1-p))*(1-p)),z=A*a-gap;
 if(C.l>(L*z).h||Q.h<=(C*69/200).l)return true;
 I d0=C-1-z,h=mx(d0/(L*Q-1),1-A/Q),mu=(1-Q)*h;
 I H(0),E(0),first(0);
 for(int j=0;j<6;j++){
  h=mx(h,(d0+mu)/(K*Q));
  if(h.l>=b.h||h.l>=(I(1)/5).h)return true;
  I budget=mn(a,(gap+C/L)/A);
  I D=1-mu+z-3*C/(5*L)-C/(L*I(budget.h));
  if(D.h<=0)return true;
  I den=I(b.h)-I(mu.l);
  if(den.h<=0)return true;
  I factor=C/Q*(1+pos((1-Q)*h)/I(den.h));
  I rem=L-factor;
  if(rem.h<=0)return true;
  I denScore=1-I(mu.l)+I(z.h)-I((C/L).l);
  if(denScore.h<=0)return true;
  I J0=product5(I((C/L).l),I(denScore.h));
  I room=budget-I(J0.l);
  if(room.h<=0)return true;
  H=(factor+mx(C/I(D.h),L*I(J0.l)*I(budget.h)/I(room.h)))/I(rem.h);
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
 I linear=mn(ratio*gap,z*a*gap/(A*a*(R+a)+gap));
 I avgD=gap/(A*a);
 I avgP=2*A*sq(a)/(5*I(max(z.l,(C/L).l)));
 linear=mn(linear,z*avgD*avgP/((1+R/a)*avgP+avgD));
 I G=z+linear+351*A*sq(a)*a/(I(8775)*R/2+2720*a);
 if(R.l>0){
   I price=.375, coeff=0;
   for(int m=2;m<=5;m++){
     I h=I(m-2)/(2*(m-1)), alpha=0;
     for(int k=1;k<=12;k++){
       I right=I(a.h)*k/12,left=I(a.h)*(k-1)/12;
       I r=I(R.l), q=1+r/right;
       I v=pos(1-price*q-h*left*(1+1/(r+left)));
       alpha=mx(alpha,h/q+sq(v)/(4*(left+price)*q));
     }
     I top(alpha.h),old(coeff.h);
     if(top.l>2*old.h) coeff=sq(top)/(4*(top-old));
   }
   G=mn(G,z+price*gap+A*coeff*sq(a));
 }
 I mid((mu.l+((1-Q)*b).h)/2);
 I N=K*pos(1-(Q*h+mu)/I(b.h))/Q;
 if(mid.l>0)N=mn(N,K*pos(1-mn((Q*h+mid)/I(b.h),(Q*h+mu)*(1-Q)/mid))/Q);
 I excess=pos(1-I(first.l)/I(b.h));
 N=mn(N,K*pos(1-h/I(b.h)+(1-Q)*excess/(2*Q)));
 I odds(((1-Q)/Q).h);
 if(first.l>0&&odds.l>0)
    N=mn(N,K*pos(1-h/I(b.h)+pos(b/I(first.l)-1)*sq(pos(odds-h/I(b.h)))/(4*odds)));
 I Z(max(z.l,(C/L).l));
 I D=1-mu+2*Z/5-Z/a;
 if(D.h<=0)return true;
 I W=Z/I(D.h);
 I J0=product5(Z,1-I(mu.l)),rest=a-I(J0.l);
 if(rest.h<=0)return true;
 W=mx(W,I(J0.l)*I(a.h)/I(rest.h));
 auto done=[&](){return (C+(d0+mu)*W).l>(K*G+N*(1-Q)*pos(z-Q*first*W)).h;};
 if(done())return true;
 I base((b-mu).h);
 if(base.l<=0)return false;
 I shift(hi(sqrt((2*A*gap).h)));
 if(shift.h<Z.l){
   I M=base+shift,x=(Z-shift)/M,v=x/(2+x);
   I lg=2*v*(1+sq(v)/3+sq(sq(v))/5+sq(sq(v))*sq(v)/7);
   I integral=lg+shift/M;
   I length=integral+sq(shift)/(2*M*(A+M));
   W=mx(W,integral+sq(length)/10+M*sq(length)*length/(150*(A+M))+sq(shift)*shift/(3*sq(M)*(A+M)));
   if(done())return true;
 }
 W=I(W.l);
 I W0=W;
 I deep((1-mu+z).h);
 if(deep.l<=0)return true;
 I B((b-mu).h), nb=mn(L,K*pos(1-(Q*h+mu)/I(b.h))/Q);
 if(nb.h<=0)return true;
 I upperC(b.h);
 I J=pos(C+(d0+mu)*W-K*G);
 for(int i=0;i<8;i++){
   I deficit=pos(C+(d0+mu)*W-N*(1-Q)*pos(z-Q*first*W)-K*z);
   W=I(max(W.l,(W0+deficit/(K*deep)).l));
   J=mx(J,(1-Q)*pos(h)*C*(1+H)/Q);
   H=I(max(H.l,(W+J/(B*I(nb.h))).l));
   I minY=4*pos(h)*C*(1+H)/(K*Q);
   I cap=b-(1-Q)*first;
   if(cap.h<=0)return true;
   H=I(max(H.l,((Q*b*W+(1-Q)*minY)/I(cap.h)).l));
   I roomPrefix=B-Q*h;
   if(roomPrefix.h<=0)return true;
   I fraction=mn(I(1),Q*pos(first-I(h.l))/I(roomPrefix.h));
   I liveNeed=pos(C+(d0+mu)*W-K*G);
   I net=z-Q*pos(first-I(h.l))*W-fraction*liveNeed/K;
   I alpha=0, huCap=0;
   if(h.l>0){
     I hu=(K*net-4*pos(h)*C)/(4*pos(h)*C+K*Q*pos(h));
     if(hu.h<=0)return true;
     huCap=I(hu.h);
     I rate=4*pos(h)*C*(1+1/I(hu.h))/(K*Q);
     I xmax=1-W/huCap;
     if(xmax.h<=0)return true;
     I capX(min(1.,xmax.h));
     I mult=capX*(1-capX/2);
     I forced=((1-Q)*(first+rate)-b*mult)/(1-mult);
     mu=I(max(mu.l,forced.l));
     if(mu.l>((1-Q)*b).h)return true;
     I gain=pos((1-Q)*(rate-pos(b-first)));
     I room=B-gain/2;
     if(room.h<=gain.l)return true;
     alpha=I((I(gain.l)/I(room.h)).l);
     H=I(max(H.l,(W/(1-alpha)).l));
   }
   if(huCap.h>0){
     I target=liveNeed/(K*huCap);
     for(int j=0;j<4;j++){
       I rate=B*(1-alpha/2)-Q*h;
       if(rate.h<=0)return true;
       alpha=I(max(alpha.l,(target/I(rate.h)).l));
       if(alpha.l>=1)return true;
     }
   }
   I unit=B*(1-alpha/2)-Q*h;
   if(alpha.l>0){
     I firstCap(mn(B,Q*upperC).h);
     I slope=B*sq(1-alpha);
     I denom=4*(firstCap+slope);
     if(denom.l>0){
       I best=B*(1-alpha)+sq(pos(firstCap-slope))/(denom*alpha);
       unit=mn(unit,best-Q*h);
     }
     for(double scale:{.5,.75,1.,1.5}){
       I t=1/(1+scale*alpha);
       I loss=pos(I(hi(sqrt(firstCap.h)))-t*I(lo(sqrt(B.h))));
       I bound=B*sq(t)+(sq(loss)+(1-alpha)*B*sq(1-t))/alpha;
       unit=mn(unit,bound-Q*h);
     }
   }
   if(unit.h<=0)return true;
   H=I(max(H.l,(W+liveNeed/(K*I(unit.h))).l));
   if(huCap.h>0){
     alpha=I(max(alpha.l,(liveNeed/(K*huCap*I(unit.h))).l));
     if(alpha.l>=1)return true;
     H=I(max(H.l,(W/(1-alpha)).l));
   }
   E=z-Q*(I(h.l)*H+pos(first-I(h.l))*W)-fraction*liveNeed/K;
   if(E.h<=0)return true;
   I rho=(pos(h)+pos(first-pos(h))/L)*C*(1+H)/(K*I(E.h));
   I rat=pos(h)*C*(1+H)/(K*I(E.h));
   if(rat.l>0.25||rho.l>=1)return true;
   I root=I(hi(sqrt(max(0.,(1-4*rat).h))));
   first=I(max(first.l,(2*h/(1+root)).l));
   first=I(max(first.l,(h/(1-I(rho.l))).l));
   if(first.l>b.h)return true;
   if(h.l>0 && rat.l>0){
     I ceiling=mn(I(b.h),K*I(E.h)*(1+root)/(2*C*(1+H)));
     upperC=mn(upperC,I(ceiling.h));
     I loss=ceiling*pos(1-2*I(lo(sqrt(rat.l))));
     I hu=(K*net-4*pos(h)*C)/(4*pos(h)*C+K*Q*pos(h));
     if(hu.h<=0)return true;
     I priceRoom=z-Q*first*W;
     if(priceRoom.h<=0)return true;
     I scale=C*(1+H)/(K*I(priceRoom.h));
     I rem=1-2*first*scale;
     if(rem.h<=0)return true;
     I minMean=sq(first)*scale/I(rem.h);
     I maxMean=K/(K+1+H)-first;
     if(Q.h<1)maxMean=mn(maxMean,(pos(b-first)+Q*loss)/(1-Q));
     if(maxMean.h<=0||minMean.l>maxMean.h)return true;
     I priceCap=1/(scale*(2+first/I(maxMean.h)));
     if(first.l<=0)return false;
     I total=K*z/(C*(1+H));
     I t=first/I(maxMean.h);
     priceCap=mn(priceCap,total/((2+t)*(1+Q*t)));
     I slack=total-2*first;
     if(slack.h<=0)return true;
     I disc=sq(1+2*Q)+4*Q*I(slack.h)/first;
     I m2=sq(first)*(1+2*Q+I(lo(sqrt(disc.l))))/(2*I(slack.h));
     minMean=mx(minMean,m2);
     if(minMean.l>maxMean.h)return true;
     upperC=mn(upperC,I(priceCap.h));
     if(first.l>upperC.h)return true;
     loss=mn(loss,upperC*pos(1-2*I(lo(sqrt(rat.l)))));
     I y=4*pos(h)*C*(1+1/I(hu.h))/(K*Q);
     if(y.l>0){
       y=I(y.l);
       y=y+alpha*sq(pos(y-b+first))/((1-alpha)*y);
       y=mx(y,minMean);
       I u=pos((1-Q)-Q*loss/I(y.l));
       if((first+u*I(y.l)).l>b.h)return true;
       mu=I(max(mu.l,((1-Q)*first+I(u.l)*pos(b-first)).l));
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
int main(){I x[]={{.03125,.25},{32646.0/32768,1},{0,.296875},{0,1}};run(x);printf("PASS %lld\n",n);}
