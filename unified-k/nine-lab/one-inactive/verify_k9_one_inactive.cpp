// Guarded nine-cost shared-first-record exclusion, N=7, at cap 448146/100000.
// Derivations and inherited interval premises: K9_ONE_INACTIVE.md.
// Compile IEEE binary64 with round-to-nearest, gradual subnormal arithmetic, no FMA or fast-math.
#include <cmath>
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cfenv>
#include <cfloat>
#include <limits>
#include <cstdint>
#include <cstring>
using namespace std;
inline uint64_t bits(double x){uint64_t b;memcpy(&b,&x,sizeof(b));return b;}
inline double value(uint64_t b){double x;memcpy(&x,&b,sizeof(x));return x;}
constexpr uint64_t maskSign=UINT64_C(0x8000000000000000);
constexpr uint64_t maskExponent=UINT64_C(0x7ff0000000000000);
inline double lo(double x){
 uint64_t b=bits(x);
 if((b&maskExponent)==maskExponent)abort();
 if((b&~maskSign)==0)return value(maskSign|1);
 return value((b&maskSign)?b+1:b-1);
}
inline double hi(double x){
 uint64_t b=bits(x);
 if((b&maskExponent)==maskExponent)abort();
 if((b&~maskSign)==0)return value(1);
 return value((b&maskSign)?b-1:b+1);
}
bool bit_layout(){
 if(bits(1.0)!=UINT64_C(0x3ff0000000000000)
    ||bits(-0.0)!=maskSign||bits(DBL_MIN)!=UINT64_C(0x0010000000000000)
    ||bits(numeric_limits<double>::denorm_min())!=1)return false;
 double set[]={0.,-0.,DBL_MIN,-DBL_MIN,DBL_MAX,-DBL_MAX,.5,-.5,1.,-1.,
             numeric_limits<double>::denorm_min(),-numeric_limits<double>::denorm_min()};
 for(double x:set)if(bits(lo(x))!=bits(nextafter(x,-numeric_limits<double>::infinity()))
                  ||bits(hi(x))!=bits(nextafter(x,numeric_limits<double>::infinity())))return false;
 return true;
}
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
// Outward square root from correctly rounded binary64 under the declared contract.
I mn(I a,I b){return {min(a.l,b.l),min(a.h,b.h)};}
I mx(I a,I b){return {max(a.l,b.l),max(a.h,b.h)};}
bool test(I t,I c,I u,I H,I yy){
 const I Ks=I(22718)/5000;
 I K=I(448146)/100000,Q=1-u,R=c*Q/(1-c),C=1;
 for(int i=10;i>0;--i)C=1+t*C/i;
 C.h=hi(C.h+1e-9);
 I N=7, L=t-sq(t)/(2*N)+sq(t)*t/(6*sq(N));
 I B=C/(1-c),d=(C-1-I(t.l)+c*(t+u))/(1-c)+sq(t)/(2*N)-sq(t)*t/(6*sq(N)),b=mx(d/(K*R),1-2*u/(3*R));
 if(b.l>=1||B.l>((K+1)*t).h)return true;
 b=I(b.l);
 I e=L-R*H,A=R*C/sq(Q),Y=mn(K*e,yy);
 if(e.h<=0|| (A*(1+H)).l>(Y*(1-b)).h)return true;
 if((4*(1+b)*u*C).l>(K*sq(Q)*sq(1-b)).h)return true;
 I r=1-I(lo(sqrt(b.l)));
 I cost=pos(u-R*r)*C/(K*Q*sq(r));
 if(H.h<(1+cost*(1+H)).l)return true;
 I coeff=I(92125)/571056, triple=I(5)/49;
 I G=L+coeff*triple*sq(L)*L/(coeff*R+triple*L);
 I y=mx(yy,(2+R)*A*(1+H)/(1+u));
 for(int j=0;j<6;j++){
   if(y.l>Y.h)return true;
   I s=u*I(y.l)/(K*R*H);
   if(s.l>=1)return true;
   I w=1-I(s.l);
   I total=H+u*I(y.l)/(K*R*w);
   I z=1-b/sq(w);
   if(z.h<=0)return true;
   y=mx(y,A*(1+total)/I(z.h));
   y=mx(y,(2+R)*A*(1+total)/(1+u));
   if(Y.h<=0)return true;
   I bh=sq(w)*(1-A*(1+total)/I(Y.h));
   if(bh.h<b.l)return true;
   I tau=u/(R*(1-I(bh.h)));
   I cap=e*(1+u*I(bh.h)/(Q*(1-I(bh.h))));
   if((4*(tau-1)*cap).h<1)return true;
   b=I(max(b.l,(1-u/(R*(1+(1+(1-I(bh.h))/(1+3*I(bh.h)))/(4*I(cap.h))))).l));
   if(b.l>bh.h)return true;
   if(B.l>(K*(G-R*b*total)+u*Y).h)return true;
   I a=mx(B/(K+1),B-1-R*(1+K*I(bh.h)));
   I dh=(K*G+u*Y-B)/I(total.l);
   if(dh.h<d.l)return true;
   a=mx(a,B-1-R-I(dh.h));
   a=mx(a,R*H+I(y.l)/K);
   if(a.l>L.h)return true;
   I den=R+1+I(a.l)*(N-1)/(2*N)-I(a.l)/L;
   if(den.h<=0||H.h<(I(a.l)/I(den.h)).l)return true;
   if(H.h<(1+a-R*H+cost*(1+H)).l)return true;
   I shift=I(hi(sqrt((2*pos(L-I(a.l))).h)));
   if(shift.h<a.l){
     I x=(I(a.l)-shift)/(R+shift),v=x/(2+x);
     I lg=2*v*(1+sq(v)/3+sq(sq(v))/5+sq(sq(v))*sq(v)/7);
     I integral=lg+shift/(R+shift);
     I lambda=mn(I(1),mn(sq(shift)/(R*(1+R)),I(a.l)/(N-1)));
     I bonus=(lambda*I(a.l)/N-sq(lambda)*(N-1)*5/(9*N))/sq(R+shift);
     I M=R+shift;
     I extra=sq(shift)*shift/(3*sq(M)*(1+M));
     I length=integral+sq(shift)/(2*M*(1+M));
     I deep=pos((B+d*total-u*Y)/K-(B-1-R-d))/(R+1+L);
     if(H.h<(integral+sq(length)/(2*N)+bonus+extra+deep).l)return true;
   }
   I rl=pos(1-I(hi(sqrt(bh.h))));
   I benefit=sq(rl)*(1+I(y.l)/K)+pos(u-R*r)*C*(1+H)/(K*Q);
   I kr=R*I((B+d*total).l)/I((G+u*e).h);
   d=I(max(d.l,(kr*b).l));
   e=mn(e,B-1-R-d-R*H);
   Y=mn(Y,K*e);
   if(Y.h<y.l)return true;
   I phi=1-b/w;
   if((B+d*H).l>(K*G+u*Y*phi).h)return true;
   // Actual shorter-support comparison on the undeformed suffix topology.
   I Glo=pos((B+d*total-u*Y)/K);
   I threshold=(Ks-K)*Glo+u*A*Q*(1+H);
   if((u*Y*phi).h<threshold.l)return true;
   if(u.h>0&&phi.h>0)y=mx(y,threshold/I((u*phi).h));
   if((u*Y*phi).h<(kr*benefit).l)return true;
   if(u.h>0&&phi.h>0)y=mx(y,kr*benefit/I((u*phi).h));
   I ymax=H+u*I(Y.h)/d;
   I disc=Y*(Y-A*(1+total))/b;
   if(disc.h<0)return true;
   ymax=mn(ymax,H+u*I(hi(sqrt(disc.h)))/I(kr.l));
   I excess=u*I(bh.h)*(1+ymax)/(1-I(bh.h))-Q;
   if(excess.h<0){
     I cap2=mn(e,Y*R/I(kr.l))+A*I(excess.h)/K;
     if(cap2.h<=0)return true;
     I gain=1+(1-I(bh.h))/(1+3*I(bh.h));
     b=I(max(b.l,(1-u/(R*(1+gain/(4*I(cap2.h))))).l));
     if(b.l>bh.h)return true;
   }
   if((B+d*total).l>(K*G+u*Y).h)return true;
   if(Y.h<y.l|| (1-A*(1+total)/I(Y.h)).h<b.l)return true;
   if((B+d*total).l>(K*G+u*Y).h)return true;
   if(u.l>0){
     I upper=1-A*(1+total)/I(Y.h);
     if(upper.h<=0)return true;
     Y=mn(Y,K*R*H/u*(1-I(lo(sqrt((b/I(upper.h)).l)))));
     if(Y.h<y.l)return true;
   }
   if((1-A*(1+total)/I(Y.h)).h<b.l)return true;
   I loss=0;
   if(u.l>0){
     I xm=R/u*(1-I(lo(sqrt((b/I((1-A*(1+total)/I(Y.h)).h)).l))));
     I m=mn(I(xm.h),I(1));
     loss=I(y.l)/K*(1/(R+m)-1/(R+1))+pos(a-R*H)/(R+1);
   }
   if((C/sq(Q)+(C/sq(Q)-1)*total).l>(K*I(bh.h)*(H-loss)+u*Y/R).h)return true;
 }
 return false;
}
long long n;
void run(I *x){
 ++n;
 if(test(x[0],x[1],x[2],x[3],x[4]))return;
 int i=0;double w=0,scale[]={4,16,8,.25,.02};
 for(int j=0;j<5;j++)if((x[j].h-x[j].l)*scale[j]>w)i=j,w=(x[j].h-x[j].l)*scale[j];
 if(w<1e-6||n>1000000L){for(int j=0;j<5;j++)printf("%.10f ",x[j].l);puts(" unresolved");exit(1);}
 I old=x[i];double m=(old.l+old.h)/2;
 if(!(old.l<m && m<old.h))abort();
 x[i].h=m;run(x);x[i]={m,old.h};run(x);x[i]=old;
}
int main(int argc,char**argv){
 volatile double smallest_normal=DBL_MIN, half=.5;
 if(argc!=2 || !numeric_limits<double>::is_iec559
    || FLT_RADIX!=2 || DBL_MANT_DIG!=53 || DBL_MIN_EXP!=-1021 || DBL_MAX_EXP!=1024
    || FLT_EVAL_METHOD!=0 || fegetround()!=FE_TONEAREST || !(smallest_normal*half>0) || !bit_layout())return 2;
 char* tail=nullptr;long parsed=strtol(argv[1],&tail,10);
 if(tail==argv[1]||*tail||parsed<0||parsed>=11)return 2;
 int j=static_cast<int>(parsed);
 I x[]={{(7+j)/32.,(8+j)/32.},{.00390625,.125},{0,.265625},{1,128},{0,3}};
 run(x);
 const long long expected[11]={71,269,1197,3423,7349,3085,1185,535,317,177,125};
 if(n!=expected[j])return 3;
 printf("PASS %d %lld\n",j,n);
}
