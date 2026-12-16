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
constexpr I LIMIT=I(1)<<59;
struct Error{};
I narrow(W x){if(x< -LIMIT||x>LIMIT)throw Error{};return I(x);}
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
A inv(A a){if(a.l<=0)throw Error{};return A((W(B)*B)/a.h,(W(B)*B+a.l-1)/a.l);}
A operator/(A a,A b){return a*inv(b);}



using Box=array<A,7>;
constexpr int dim=6;
I abs1(I x){return x<0?-x:x;}
I floor1(W x){return narrow(x>>40);}
I ceil1(W x){return narrow((x+B-1)>>40);}
struct T{
 I c,e,d[dim];
 T(I n=0):c(narrow(W(n)*B)),e(0),d{}{}
 T(A x):c((x.l+x.h)>>1),e(x.h-c),d{}{}
 T(A x,int k):T(x){d[k]=e;e=0;}
 I range()const{
   I r=e;
   for(int i=0;i<dim;++i)r+=abs1(d[i]);
   return narrow(r);
 }
 A value()const{I r=range();return A(c-r,c+r);}
};
T operator+(const T&a,const T&b){
 T t;t.c=narrow(a.c+b.c);t.e=narrow(a.e+b.e);
 for(int i=0;i<dim;++i)t.d[i]=narrow(a.d[i]+b.d[i]);
 return t;
}
T operator-(const T&a,const T&b){
 T t;t.c=narrow(a.c-b.c);t.e=narrow(a.e+b.e);
 for(int i=0;i<dim;++i)t.d[i]=narrow(a.d[i]-b.d[i]);
 return t;
}
T operator*(const T&a,const T&b){
 T t;t.c=floor1(W(a.c)*b.c);
 for(int i=0;i<dim;++i)t.d[i]=floor1(W(a.c)*b.d[i]+W(b.c)*a.d[i]);
 t.e=narrow(ceil1(W(abs1(a.c))*b.e+W(abs1(b.c))*a.e+W(a.range())*b.range())+7);
 return t;
}

T inv(const T&a){
 I k=a.range(),l=a.c-k;
 if(l<=0)throw Error{};
 T t;t.c=narrow(W(B)*B/a.c);
 A coeff=A(t.c,t.c+1)*A(t.c,t.c+1);
 for(int i=0;i<dim;++i)t.d[i]=floor1(-W(coeff.l)*a.d[i]);
 I residual=narrow(ceil1(W(a.e)*coeff.h+W(k)*(coeff.h-coeff.l))+7);
 I quadratic=ceil1(W(ceil1(W(k)*coeff.h))*narrow((W(B)*k+l-1)/l));
 t.c=narrow(t.c+quadratic/2);t.e=narrow(residual+(quadratic+1)/2);
 return t;
}
T operator/(const T&a,const T&b){return a*inv(b);}
const T K(A(B*462573/100000,(B*462573+99999)/100000));

struct Eval{
 T g[6],mu[6],b[6],ell[7],z[6],dq[7],part[7],ta[7],D[6],Z[6],W[6],bot[7],top[7],V,Y,H,R;
 Eval(const Box&box){T a[7];for(int i=0;i<6;++i)a[i]=T(box[i],i);a[6]=T(box[6]);
   T s=a[6];Y=1-s;ta[6]=0;part[0]=0;dq[6]=1;
   for(int i=5;i>=0;--i){ta[i]=ta[i+1]+a[i];b[i]=1+ta[i+1];dq[i]=dq[i+1]*(1-a[i]);}
   V=1+ta[0]*Y;
   T d=0,pp=1;
   for(int i=0;i<6;++i){
    pp=pp*(1-a[i]);
    d=d+a[i]*(inv(pp)-Y);
    W[i]=a[i]*Y;
    D[i]=s+part[i]*Y;part[i+1]=part[i]+a[i];
    Z[i]=s+part[i+1]*Y;
    z[i]=Z[i]/V;
   }
   ell[0]=d/K;
   R=inv(K)-ta[0];
   for(int i=0;i<6;++i){
    ell[i+1]=(1-a[i])*ell[i]+a[i]*Z[i];
    R=R+ell[i]*(a[i]/Z[i]+W[i]*W[i]/(D[i]*Z[i]*V));
   }
   R=R+ell[6]/V;
   bot[6]=0;
   for(int i=5;i>=0;--i)bot[i]=(1-a[i])*bot[i+1]+W[i]*(inv(D[i])+ta[i+1]/Z[i]);
   top[0]=0;
   H=0;
   for(int i=0;i<6;++i){
    top[i+1]=(1-a[i])*top[i]+ell[i]*a[i]*W[i]*(D[i]+Z[i])/Z[i]/D[i]/D[i];
    g[i]=a[i]*(top[i]+(1+bot[0])/(K*dq[i])+1+bot[i+1]-
          ell[i]*(ta[i+1]*Y/Z[i]/Z[i]+(1+part[i+1]*Y)/D[i]/D[i]));
    H=H+b[i]*g[i];
   }
   for(int j=1;j<6;++j){
    T late=0,early=0;
    for(int i=1;i<j;i++)early=early+(part[i+1]-a[0])*g[i];
    for(int i=j;i<6;i++)late=late+b[i]*g[i];
    mu[j]=(late*(1+part[j]-a[0])+early*ta[j])/b[0];
   }
 }
};


constexpr int N=6;
A point(I x){return A(x,x);}
A square(A x){if(x.l>=0)return x*x;if(x.h<=0)return (-x)*(-x);I h=max(-x.l,x.h);return A(0,ceil1(W(h)*h));}
const A k=K.value();
void weights(const Box& x,const Eval& e,T (&beta)[6],T& Q){
 T p=1,tq=inv(e.dq[0]),ep=(13-tq)/(12*K);
 for(int i=0;i<N;i++){
  T a(x[i],i);
  beta[i]=a*((13*e.dq[i+1]-1)/12+ep*p);
  Q=Q+beta[i]*e.b[i]*e.b[i]/e.z[i];
  p=p*(1-a);
 }
}
bool gate(const Box& x,const Eval& e) {
 T beta[6],TQ=0;weights(x,e,beta,TQ);
 const A Q=TQ.value(),Hv=e.H.value(),val=e.R.value();
 if(val.l<=0||Q.l<=B/10||Hv.l<-20*B||Hv.h>20*B)return false;
 // Both enclosures retain all hazard dependence available before selection.
 const T c=e.H/TQ;const A delta=Hv/Q;
 A m[N]{};
 I mm=0;
 for(int j=1;j<N;j++) {
    T early=0,late=0;
    for(int i=1;i<j;i++)early=early+(e.part[i+1]-T(x[0],0))*beta[i]*e.b[i]/e.z[i];
    for(int i=j;i<N;i++)late=late+e.b[i]*beta[i]*e.b[i]/e.z[i];
    const T mu1=(late*(1+e.part[j]-T(x[0],0))+early*e.ta[j])/e.b[0];
    const A miv=e.mu[j].value()-delta*mu1.value();
    I ml=miv.l;
    try { ml=max(ml,(e.mu[j]-c*mu1).value().l); }catch(const Error&){}
    if(ml<-B)return false;
    m[j]=point(max(I(0),-ml));mm=max(mm,m[j].h);
 }
 if(mm==0){
  I p=0;
  for(int i=0;i<N;i++){
    const A r=delta*e.b[i].value()/e.z[i].value();
    p=max(p,r.h);
  }
  if(p>=(15*B)/16)return false;
  return (val-square(Hv)/(2*Q*(1-point(p)))).l>=0;
 }
 A adj=0,loss=0;
 for(int i=0;i<N;i++){
   const A a=x[i],b=beta[i].value(),j=e.b[i].value(),z=e.z[i].value();
   if(b.l<=0||z.l<=0)return false;
   const A ww=-delta*b*j/z+(1+a)*m[i]-(i+1<N?m[i+1]:A(0))-adj*a;
   adj=(1-a)*adj+m[i]*a;
   A ll=ww/b;
   if(ll.l<-(15*B)/16)return false;
   const A fac=point(B+min(I(0),ll.l));
   loss=loss+z*square(ww)/(2*b*fac);
 }
 return (val-loss).l>=0;
}

constexpr I lo[6]={10,12,14,16,18,18},hi[6]={22,26,30,32,34,36};
long long calls=0,covered=0,positive=0,depth=0,checks=0,exc=0;
bool go(Box x,int d,I trial){
 ++calls;depth=max(depth,(long long)d);
 I Asl=0,Ash=0;
 for(int i=0;i<N;i++){Asl+=x[i].l;Ash+=x[i].h;}
 if(Ash<=3*B/8||Asl>=3*B/4){++positive;return true;}
 bool inner=true,lt=true;for(int j=0;j<N;j++){
  if(x[j].l<lo[j]*B/256||x[j].h>hi[j]*B/256)inner=false;
  if(x[j].h-x[j].l>B/16)lt=false;
 }
 if(inner){++covered;return true;}
 if(lt)try{
  ++checks;
  if(trial==0 || d%6==0){
   // Bisection is only rational trial selection, not a proof of a root.
   I l=B/40,h=3*B/8;
   if(trial>0){l=max(l,trial-B/32);h=min(h,trial+B/32);}
   Box center;for(int i=0;i<N;i++)center[i]=point((x[i].l+x[i].h)/2);
   for(int j=0;j<10;j++) {
    center[6]=point((l+h)/2);Eval g(center);
    if(g.H.c>=0)h=center[6].l;else l=center[6].h;
   }
   trial=(l+h)/2;
  }
  x[6]=point(trial);
  Eval e(x);
  if(gate(x,e)){++positive;return true;}
  if(d>=58){
   for(const int k:{-2,-4,2,4,-6,6,-8,8}){
    const I shift=trial+k*(B/512);
    if(shift<=0||shift>=B)continue;
    Box z=x;z[6]=point(shift);
    try{Eval es(z);if(gate(z,es)){++positive;return true;}}catch(Error&){}
   }
  }
  if(d>=100||calls>=200000000){
   const A val=e.R.value(),h=e.H.value();
   printf("FAIL calls=%lld depth=%lld inner=%lld positive=%lld R=%f:%f H=%f:%f\n",calls,depth,covered,positive,double(val.l)/B,double(val.h)/B,double(h.l)/B,double(h.h)/B);
   for(A j:x){printf("[%lld,%lld] ",(long long)j.l,(long long)j.h);}puts("");
   for(int j=1;j<N;j++){const A m=e.mu[j].value();printf("[%f,%f] ",double(m.l)/B,double(m.h)/B);}puts("");return false;
  }
 }catch(Error&){++exc;if(d>=100)return false;}
 if(calls%1000000==0){
  fprintf(stderr,"calls=%lld depth=%lld inner=%lld positive=%lld checks=%lld errors=%lld",calls,depth,covered,positive,checks,exc);
  for(int i=0;i<N;i++)fprintf(stderr," [%lld,%lld]",(long long)x[i].l,(long long)x[i].h);
  fputc('\n',stderr);
 }
 int k=-1;I width=0;
 for(int j=0;j<N;j++)if(x[j].h-x[j].l>width){width=x[j].h-x[j].l;k=j;}
 if(k<0||width<2)return false;
 Box right=x;I cut=(x[k].l+x[k].h)/2;x[k].h=cut;right[k].l=cut;
 return go(x,d+1,trial)&&go(right,d+1,trial);
}

int main(int argc,char**argv){
 Box x;for(int j=0;j<N;j++)x[j]=A(B/125,B/4);
 if(argc>1){
  int c=atoi(argv[1]);if(c<0||c>=12)return 2;
  for(int j=0;j<N;j++){
   if(c==j*2){x[j].h=lo[j]*B/256;break;}
   if(c==j*2+1){x[j].l=hi[j]*B/256;break;}
   x[j]=A(lo[j]*B/256,hi[j]*B/256);
  }
 }
 if(argc>2&&argv[2][0]!='d'){
  if(atoi(argv[1])!=0)return 2;
  const I band=atoi(argv[2]);
  if(band<0||band>=8)return 2;
  const I lo=B/125,hi=B/32,w=hi-lo;
  x[0]=A(lo+w*band/8,lo+w*(band+1)/8);
 }

 if(argc>2&&argv[2][0]=='d'){
   const char* p=argv[2]+1;
   for(;*p;++p){
    if(*p!='0'&&*p!='1')return 2;
    int k=-1;I width=0;
    for(int j=0;j<N;j++)if(x[j].h-x[j].l>width){width=x[j].h-x[j].l;k=j;}
    if(k<0||width<2)return 2;
    I md=(x[k].l+x[k].h)/2;
    if(*p=='0')x[k].h=md;else x[k].l=md;
   }
   fprintf(stderr,"DFS prefix %s:",argv[2]+1);
   for(int i=0;i<N;i++)fprintf(stderr," [%lld,%lld]",(long long)x[i].l,(long long)x[i].h);
   fputc('\n',stderr);
 }
 // Strict-canonical-violation caps independently proved by
 // TWO-EXTREME-MASS. First keep the old DFS prefix geometry exactly.
 // On each closed strip, clip only the other five upper coordinates.
 if(argc<2 || atoi(argv[1])!=0)return 2;
 const array<I,4> edges{B/125,B/36,B/32,10*B/256};
 const array<I,3> upper{15*B/64,121*B/512,123*B/512};
 for(int w=0;w<3;w++){
  Box y=x;
  y[0].l=max(y[0].l,edges[w]);
  y[0].h=min(y[0].h,edges[w+1]);
  bool empty=y[0].l>y[0].h;
  for(int i=1;i<N;i++){y[i].h=min(y[i].h,upper[w]);empty|=y[i].l>y[i].h;}
  if(!empty&&!go(y,0,0))return 1;
 }
 printf("CAPPED PASS calls=%lld depth=%lld inner=%lld positive=%lld checks=%lld errors=%lld\n",calls,depth,covered,positive,checks,exc);
}
