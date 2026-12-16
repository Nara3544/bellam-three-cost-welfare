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
A inv(A a){assert(a.l>0);return A((W(B)*B)/a.h,(W(B)*B+a.l-1)/a.l);}
A operator/(A a,A b){return a*inv(b);}



using Box=array<A,7>;
constexpr int dim=7;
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
 t.e=narrow(ceil1(W(abs1(a.c))*b.e+W(abs1(b.c))*a.e+W(a.range())*b.range())+8);
 return t;
}

T inv(const T&a){
 I k=a.range(),l=a.c-k;
 if(l<=0)throw Error{};
 T t;t.c=narrow(W(B)*B/a.c);
 A coeff=A(t.c,t.c+1)*A(t.c,t.c+1);
 for(int i=0;i<dim;++i)t.d[i]=floor1(-W(coeff.l)*a.d[i]);
 I residual=narrow(ceil1(W(a.e)*coeff.h+W(k)*(coeff.h-coeff.l))+8);
 I quadratic=ceil1(W(ceil1(W(k)*coeff.h))*narrow((W(B)*k+l-1)/l));
 t.c=narrow(t.c+quadratic/2);t.e=narrow(residual+(quadratic+1)/2);
 return t;
}
T operator/(const T&a,const T&b){return a*inv(b);}
const T K(A(B*462573/100000,(B*462573+99999)/100000));
const A bound(172*B/462573,(172*B+462572)/462573);
const A one(1);
const array<int,7> lm={10,12,14,16,18,18,19},hm={22,26,30,32,34,36,28};
struct Eval{
 T g[6],mu[6],b[6],ell[7],z[6],dq[7],part[7],ta[7],D[6],Z[6],W[6],bot[7],top[7],V,Y,H,R;
 Eval(const Box&box){T a[7];for(int i=0;i<7;++i)a[i]=T(box[i],i);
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
bool passes(const Box&a,const Eval&e){
 T y=e.Y;
 for(int j=1;j<6;++j){
   if(e.mu[j].value().l<=0)return false;
   T term=e.mu[j]*e.z[j];
   T rem=1-y*63/64+e.part[j+1]*(1-T(A(B/38,B/38)));
   if((term*y/64-T(bound)*rem).value().l<0)return false;
   y=y*63/64;
   
   T switchMin=A(2*B/256,2*B/256);
   if((term*switchMin*e.b[0]-T(bound)*e.z[0]*e.V*e.ta[j]*(1+e.part[j+1])).value().l<0)return false;
 }
 return true;
}
long long count1=0,pass1=0,pass2=0,pass3=0;
int md=0;
bool run(Box a,int d=0){
 ++count1;md=max(md,d);
 if(count1%100000==0)fprintf(stderr,"nodes %lld depth %d pass %lld alt %lld\n",count1,md,pass1,pass2);
 try {
 Eval e(a);
 if(passes(a,e)){++pass1;return true;}
 bool signs=true;
 for(int i=1;i<6;++i)if(e.mu[i].value().l<0)signs=false;
 if(signs&&e.R.value().l>=0){++pass2;return true;}
 if(!signs&&d>=10){
   for(int k=22;k<=28;k+=2)if(k*(B/256)>=a[6].h) {
      Box u=a;u[6]=A(k*(B/256),k*(B/256));Eval f(u);
      bool valid=f.H.value().h<=0&&f.R.value().l>=0;
      for(int j=1;j<6&&valid;++j)valid=f.mu[j].value().l>=0;
      if(valid){++pass3;return true;}
   }
 }
 if(d>=75||count1>5000000){
    for(A u:a)fprintf(stderr,"[%f,%f] ",double(u.l)/B,double(u.h)/B);
    fprintf(stderr,"\nRmin %f Hmax %f\n",double(e.R.value().l)/B,double(e.H.value().h)/B);
    for(int i=1;i<6;++i)fprintf(stderr,"mu%d %f ",i+1,double(e.mu[i].value().l)/B);
    fprintf(stderr,"\n");
    return false;
 }
 }catch(const Error&){assert(d<75);}
 int j=0;I widest=0;
 for(int i=0;i<7;++i){
   I weight=(a[i].h-a[i].l)*(i==6?3:i<2?2:1);
   if(weight>widest){j=i;widest=weight;}
 }
 auto l=a,r=a;I m=(a[j].l+a[j].h)/2;l[j].h=m;r[j].l=m;
 return run(l,d+1)&&run(r,d+1);
}
int main(){
 Box x;for(int j=0;j<7;++j)x[j]=A(lm[j]*(B/256),hm[j]*(B/256));
 bool ok=run(x);
 printf("%s nodes %lld depth %d direct %lld positive %lld alt %lld\n",ok?"PASS":"FAIL",count1,md,pass1,pass2,pass3);
 return !ok;
}
