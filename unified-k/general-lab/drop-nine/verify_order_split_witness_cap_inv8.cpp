// Nine-cost witness-cap variant, K <= 448146/100000, with at most eight positive hazards.
// Each slice is an independent closed cover.
// Compile C++17 under IEEE binary64, nearest, gradual underflow, no contraction, no fast math.
// Run with exactly one slice number in [0,29]. PASS iff the entire slice returns.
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
I exp1(I x){I s=1;for(int i=10;i;i--)s=1+x*s/i;return s;}
I sq(I a){return a*a;}
I powp(I a,int n){ I r=1; for(;n;n--) r=r*a; return r; }
I pos(I a){return {max(0.,a.l),max(0.,a.h)};}
// <=8 positive hazards (fill absent ranks with 0). Floors u,b may be relaxed
// in an ambiguous comparison; a pinned branch is taken only past an upper endpoint.
// For lower endpoint A0 and floors U>=B, convexity of -log(1-a) and pairwise
// averaging minimize the inverse survival at total max(A0,U+B): pin U, then B,
// and equalize the remaining coordinates. Dropping a floor in an ambiguous
// comparison only relaxes the minimization, so the returned lower endpoint is safe.
I inv8(I A,double u,double b=0){
  if(b>u)swap(u,b);
  I t0=I(A.l)/8;
  if(u>t0.h){
    I t1=pos(I(A.l)-u)/7;
    if(b>t1.h){
      I t2=pos(I(A.l)-u-b)/6;
      return 1/((1-I(u))*(1-I(b))*powp(1-t2,6));
    }
    return 1/((1-I(u))*powp(1-t1,7));
  }
  return 1/powp(1-t0,8);
}
inline I log_finite(I y){
 // Evaluate logarithm using certified positive atanh coefficients.
 if(!(y.l>=1&&y.h>=y.l&&y.h<=0x1p28)){fprintf(stderr,"log scale: [%.17g,%.17g]\n",y.l,y.h);abort();}
 auto point_log=[](double Y){
   int k;
   double f=frexp(Y,&k)*2.0;--k; // exact scaling of finite positive Y
   if(!(1<=f&&f<2&&0<=k&&k<=28))abort();
   I z=(I(f)-1)/(I(f)+1),t=z*z;
   I s=0;
   for(int i=23;i>0;i-=2)s=1./I(i)+t*s;
   // The degree-23 Taylor tail is < 2 * (1/3)^25 / (25*(1−1/9)) < 2^-42.
   // The neighboring binary64 values bound log 2 (Machin-free atanh proof).
   I L2(lo(0x1.62e42fefa39efp-1),hi(0x1.62e42fefa39efp-1));
   return 2*z*s+k*L2+I(0,0x1p-42);
 };
 return {point_log(y.l).l,point_log(y.h).h};
}
I logR(I a,I r){
 // Each physical argument is a nonnegative gain or gain bound.
 // A directed lower endpoint may nevertheless be slightly negative.
 if(!(a.h>=0&&r.l>0&&a.h<=4)){fprintf(stderr,"log inputs %.17g %.17g | %.17g %.17g\n",a.l,a.h,r.l,r.h);abort();}
 I y=1+pos(a)/r;
 // Rounding of log(1+0) produces a minute negative directed slack.
 y.l=max(1.,y.l);
 return log_finite(y);
}
I integral(I a,I r){return a*a/4-r*a/2+r*r*logR(a,r)/2;}
bool test(I A,I r,I u,I H){
 if(u.l>A.h||u.l>=1)return true;
 I k=(I(448146)/100000).h,R=r+u,t=max((exp1(max(0.,(I(A.l)-u.l).l))/(1-I(u.l))).l,inv8(A,u.l).l);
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
 I start=I(3)/100*(1+r),end=I(17)/100*(1+r),gap=(I(3)/20).h;
 al=max(al.l,((1-gap)*A+gap*start).l);
 for(int j=0;j<4;j++){
   d=max(d.l,(sq(r)*(kl/R-th*(1+H)/(1-u)/(1+e))).l);
   c=max(c.l,(1+r+al+d).l);
   kl=max(kl.l,((c+d*H)/g).l);
   if(kl.l>k.h)return true;
   al=max(al.l,(c/(k+1)).l);
 }
 I dn=max((d/k).l,(sq(r)*(1/R-th*(1+H)/kl/(1-u)/(1+e))).l);
 I du=min(r.h,((1+eu-R*t*(1+H)/(1-u)/k)/(R/sq(r)+eu/R)).h);
 I Z=(1+H)*max((c/k).l,((1+r+al)/k+dn).l);
 for(int rep=0;rep<4;rep++){
   I zh=(g-dn*H)/(1+r);
   dn=max(dn.l,(sq(r)*(1/R-zh*(1+H)/(1-u)/(1+e))).l);
 }
 I theta=min((th/kl).h,((g-dn*H)/(1+r)).h);
 start=max(start.l,u.l);
 if(start.l>end.h)return true;
 double width=max({A.h-A.l,3*(r.h-r.l),2*(u.h-u.l),.22*(H.h-H.l)});
 auto cover=[](auto&& self,I span,double tol,auto& reject)->bool{
   if(reject(span))return true;
   if(span.h-span.l<=tol)return false;
   double mid=(span.l+span.h)/2;
   return self(self,{span.l,mid},tol,reject)&&self(self,{mid,span.h},tol,reject);
 };
 auto prefix=[&](I P){
   I D=r+P,f=pos(1-P);
   I gap=(I(3)/20).h;
   for(int l=0;l<4;l++){

     // g <= 1 - D*(H+C/A)/k - (1-P)*(1-du/D);
     // At minimum cumulative P, slope with respect to g is >= H/k + (1-P-gap)*du/(D+gap)^2.
     I B=(H+c/A)/k;
     I rem=1-D*B-(1-P)*(1-du/D);
     if(rem.h<0){gap=-1;break;}
     I m=B+du*(1+r)/D/(D+gap);
     gap=min(gap.h,(rem/m).h);
   }
   if(gap.h<0)return true;
   I X=logR(P,r);
   I amin=max(al.l,((1-gap)*A+gap*P).l);
   if(amin.l>A.h)return true;
   if(((1+r+amin+d+d*H)-k*g).l>0)return true;
   if((u/r+logR(pos(P-u),R)+logR(pos(amin-P),D+gap)).l>H.h)return true;
   I b=0;
   I loss=pos(D*(P-u)-R*(1-P+u))*P/(1-P+u);
   I dl=pos(dn-loss);
   I need=0;
   {
     if((dl/r/D+dl*sq(u)/sq(r)/R/P+dl*pos(amin-D*H)/sq(D)+D*X/P-1-(1+H)*(theta+1-(dl-sq(P)/2)/D)).l>0)return true;
     I F=sq(I(P.l))/(r.h*sq(I(r.h)+P.l))+2*(logR(P.l,r.h)-I(P.l)/(I(r.h)+P.l));
     I add=pos(u*(u/(r*R)+1/sq(r)-(1-u)/sq(R))-sq(u)/r/sq(R)-2*(logR(u,r)-u/R));
     need=dl*(F+add)-(1+pos(A-r*H))*2*(I(P.h)-I(r.l)*logR(P.h,r.l));
     for(int z=0;z<3;z++){
       I T=pos(A-P-b),U=D+b;
       I m=min(pos(A-r*H).h,(I(T.h)-U.l*logR(T.h,I(U.l)+gap)).h);
       b=max(b.l,pos(need*D/P/(1+m)).l);
     }
   }
   if(b.l>=1||b.l>(A-P).h)return true;
   I T=pos(A-P-b),U=D+b;
   I m=min(pos(A-r*H).h,(I(T.h)-U.l*logR(T.h,I(U.l)+gap)).h);
   I slope=(1-f*pos(1-du/D))/D;
   if((Z/(1-b)-slope*(1+(1+pos(A-P))*m)).l>0)return true;
   I inv=max((exp1(pos(A-u.l-b).l)/((1-I(u.l))*(1-b))).l,inv8(A,u.l,b.l).l);
   if(inv.l>th.h)return true;
   if(((1+r)*(inv-1)-A).l>dh.h)return true;
   I gg=g-sq(b)*(1-sq(r/D))/4;
   I cc=(1+r)*inv,dd=max(d.l,(cc-1-r-A).l);
   cc=max(cc.l,(1+r+amin+dd).l);
   if((cc+dd*H-k*gg).l>0)return true;
   I zz=(1+H)*max((cc/k).l,((1+r+amin)/k+dn).l);
   if((u/r+logR(pos(P-u),R)+b*(1-gap)/(D+gap)+logR(pos(amin-P-b),U+gap)).l>H.h)return true;
   I w=pos(H-u/r-logR(pos(P-u),R)-b*(1-gap)/(D+gap));
   I N=pos(1-du/D);
   I n0=1+(sq(P)/2+P*gap-dn)/(D+gap);
   I ch=max(1.,(1+r+amin).l);
   I required=dn*(1+H)/(1-b)+(ch*(1+H)/(1-b)-H)/k;
   if((required-n0-w+f*N*pos(w-m)-pos(A-P)*slope*m).l>0)return true;
   I children=u*pos(amin/R-H)+pos(P-u)*pos(amin/D-H);
   auto decline=[&](I h){
     I y=1-h,V=D+h;
     I bw=pos(H-children-u/r-logR(pos(P-u),R)-b*y/V);
     I n=pos(1-du/V);
     I sl=(1-f*n)/V;
     I nmax=1+(sq(P)/2+P*h-dn)/V;
     I req=dn*(1+H)/(1-b)+(ch*(1+H)/(1-b)-y*H)/k;
     if((zz/(1-b)+h*n-y*sl-sl*(1+pos(A-P))*m).l>0)return true;
     if((req-y*nmax-y*bw+f*n*pos(y*bw-m)-pos(A-P)*sl*m).l>0)return true;
     if((D*(P-u)-R*(1-P+u)).h<=0){
       I lower=dn/r/D+dn*sq(u)/sq(r)/R/P+dn*pos(amin-D*H)/sq(D)+D*X/P-1;
       if((lower-(1+H)*(theta+1-(dn-sq(P)/2)/D)).l>0)return true;
     }
     if((V*(H+cc/A)/k+(y-P)*n+h).l>1)return true;
     I top=min(1.,(A-P).h);
     if(top.h<b.l)return true;
     auto hazard=[&](I B){
       if(B.l>=1)return true;
       I T1=pos(A-P-B),U1=V+B*y;
       I M=min(m.h,(I(T1.h)-U1.l*logR(T1.h,I(U1.l)+pos(gap-h).h)).h);
       I W=logR(T1*(1-gap),U1+gap-h);
       I Wplus=H-children-u/r-logR(pos(P-u),R)-B*y/V;
       if(Wplus.h<W.l)return true;
       Wplus=I(Wplus.h)-B*pos(T1*(1-gap)-U1*Wplus)/U1;
       if(Wplus.h<W.l)return true;
       I alpha=pos(y*W-M);
       if((zz/(1-I(B.l))+h*n-y*sl+f*n*alpha-sl*(1+B*y)*M).l>0)return true;
       I req1=dn*(1+H)/(1-I(B.l))+(ch*(1+H)/(1-I(B.l))-y*H)/k;
       if((req1-y*nmax-y*Wplus+f*n*pos(y*Wplus-M)-B*sl*M).l>0)return true;
       I invB=max((exp1(pos(A-u.l-B.l).l)/((1-I(u.l))*(1-I(B.l)))).l,inv8(A,u.l,B.l).l);
       I ca=(1+r)*invB;
       I gd=gg-(sq(B)-sq(b))*(1-sq(r/D))/4-sq(B)*logR(T1,D+B)/2;
       I dn1=max(dn.l,((ca-1-r-A)/k).l);
       if((ca/k+dn1*H-gd).l>0)return true;
       if((dl/r/D+dl*sq(u)/sq(r)/R/P+dl*pos(amin-D*H)/sq(D)+D*X/P-1-(1+H)*((gd-dn1*H)/(1+r)+1-(dl-sq(P)/2)/D)).l>0)return true;
       if((need+dl*P*(h+B*alpha)/sq(D)-(y+M)*B*P/D).l>0)return true;
       I ah=min(A.h,((1+r)*(th-1)-d).h);
       I tail=pos(ah-P-B*y);
       I loW=logR(pos(amin-P-B*y),U1+gap-h);
       I stronger=min(M.h,pos(tail-U1*loW).h);
       if((need+dl*P*(h+B*pos(y*loW-stronger))/sq(D)-(y+stronger)*B*P/D).l>0)return true;
       I mcoef=f*n+B*sl;
       I wc=y*(1-f*n)-U1*mcoef;
       I maxsum=mcoef*min(tail.h,T1.h)+wc*I(W.l,Wplus.h);
       if((req1-y*nmax-maxsum).l>0)return true;
       return false;
     };
     return cover(cover,{b.l,top.h},max(.002,width),hazard);
   };
   return cover(cover,{0,gap.h},max(.001,width*.4),decline);
 };
 return cover(cover,{start.l,end.h},max(.0006,width*.2),prefix);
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
int main(int argc,char**argv){
 volatile double smallest_normal=DBL_MIN, half=.5;
 if(argc!=2 || !numeric_limits<double>::is_iec559
    || FLT_RADIX!=2 || DBL_MANT_DIG!=53 || DBL_MIN_EXP!=-1021 || DBL_MAX_EXP!=1024
    || FLT_EVAL_METHOD!=0 || fegetround()!=FE_TONEAREST || !(smallest_normal*half>0) || !bit_layout())return 2;
 char* tail=nullptr;
 long parsed=strtol(argv[1],&tail,10);
 if(tail==argv[1]||*tail||parsed<0||parsed>=30)return 2;
 int j=static_cast<int>(parsed);
 if(j<0||j>=30)return 2;
 I x[]={{.125+j/16.,.125+(j+1)/16.},{0,4},{0,1},{0,128}};
 rec(x);printf("PASS %d %lld\n",j,n);
}
