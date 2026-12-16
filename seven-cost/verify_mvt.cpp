// Seven-cost diagonal refinement: read the Bernstein tensor on stdin.
// Compile as C++20 on a 64-bit Linux platform with signed 128-bit arithmetic.
#ifdef NDEBUG
#error Assertions must be enabled
#endif
#if __cplusplus < 202002L
#error C++20 required
#endif
#include <cstdio>
#include <cassert>
#include <cstdlib>
#include <algorithm>
#include <array>
#include <memory>
#include <cstdint>
using namespace std;
using I=int64_t;
using W=__int128;
constexpr I B=I(1)<<54, M=100000000;
constexpr int nb[7]={9,8,7,6,5,4,8}, L=9*8*7*6*5*4*8;
constexpr I G=1<<19,center[7]={5630308,7157420,8265670,9060784,9686575,10241737,8667352};
static_assert(sizeof(I)==8);
I narrow(W a) {assert(a>=-W(B)*450&&a<=W(B)*450);return I(a);}
struct A{
 I l,h;
 A(I x=0):l(narrow(W(x)*B)),h(l){}
 A(W x,W y):l(narrow(x)),h(narrow(y)){assert(x<=y);}
};
A operator+(A a,A b){return A(W(a.l)+b.l,W(a.h)+b.h);}
A operator-(A a,A b){return A(W(a.l)-b.h,W(a.h)-b.l);}
A operator-(A a){return A(-a.h,-a.l);}
A operator*(A a,A b){
 if(a.l>=0&&b.l>=0)return A((W(a.l)*b.l)>>54, (W(a.h)*b.h+(B-1))>>54);
 W e=W(a.l)*b.l,f=W(a.l)*b.h,g=W(a.h)*b.l,h=W(a.h)*b.h;
 return A(min(min(e,f),min(g,h))>>54,(max(max(e,f),max(g,h))+(B-1))>>54);
}
A operator/(A a,A b){
 assert(b.l>0);
 W l=a.l,h=a.h,ld=l<0?b.l:b.h,hd=h<0?b.h:b.l;
 return A((l*B-(l<0?ld-1:0))/ld,(h*B+(h>0?hd-1:0))/hd);
}
using Vec=array<A,7>;
struct J {
 A v; Vec g;
 J(int x=0):v(x),g{}{}
 J(A x):v(x),g{}{}
};
J operator+(const J&a,const J&b){J c(a.v+b.v);for(int i=0;i<7;i++)c.g[i]=a.g[i]+b.g[i];return c;}
J operator-(const J&a,const J&b){J c(a.v-b.v);for(int i=0;i<7;i++)c.g[i]=a.g[i]-b.g[i];return c;}
J operator*(const J&a,const J&b){J c(a.v*b.v);for(int i=0;i<7;i++)c.g[i]=a.g[i]*b.v+a.v*b.g[i];return c;}
J operator/(const J&a,const J&b){J c(a.v/b.v);for(int i=0;i<7;i++)c.g[i]=(a.g[i]-c.v*b.g[i])/b.v;return c;}
// Zero-based rows. T either propagates value intervals or carries seven
// partial derivatives alongside them. Lq[i] includes the D-prefix.
template<class T>struct Model{
 T a[6],w[6],D[7],Lq[6],h[6][6],gap[6][6],x;
 Model(const array<T,7>&z){
  x=1-z[6];T q=1,om=0, mean=0;
  D[0]=z[6];
  for(int i=0;i<6;i++){
   a[i]=z[i];w[i]=x*a[i];D[i+1]=D[i]+w[i];
   q=q*(1-a[i]);om=om+(1-om)*a[i];
   mean=(1-a[i])*mean+a[i]*(z[6]+x*om);
   T H=1,gg=0;
   for(int j=i-1;j>=0;j--){
    h[i][j]=H;gap[i][j]=gg;
    gg=gg+H*a[j];H=H*(1-a[j]);
   }
  }
  Lq[0]=mean;
  T K=A(W(B)*46257295580142/10000000000000LL,(W(B)*46257295580142+9999999999999LL)/10000000000000LL);
  for(int i=0;i<5;i++)Lq[i+1]=(1-a[i])*Lq[i]+q*a[i]*K*D[i+1];
  T prefix=1;
  for(int i=0;i<6;i++){
   Lq[i]=Lq[i]*prefix;prefix=prefix*D[i];
  }
 }
 // q (product of D's at earlier indices) (D_i+y) (h_i(y)-n_i(y)).
 T branch(int i,T y){
  T v=0,skip=1;
  for(int j=i-1;j>=0;j--){
   T gain=a[j]*(gap[i][j]*x+h[i][j]*y);
   T t=a[j]*h[i][j]*(x-y);
   T ratio=D[j]/(D[j]+t);
   v=v+skip*gain*ratio*(branch(j,t)+Lq[j]*gain/D[j+1]);
   skip=skip*D[j];
  }
  return v;
 }
 T eval(){
  T ans=0,skip=1;
  for(int i=5;i>=0;i--){
   ans=ans+skip*w[i]*branch(i,0);
   skip=skip*D[i];
  }
  return ans;
 }
};
using Box=array<pair<I,I>,7>;
long calls=0,inner=0,sgn=0,cr=0,af=0;int md=0;
A val(I n,I d){assert(0<n&&n<d);return A(W(n)*B/d,(W(n)*B+d-1)/d);}
bool bound(const I *b,Box box,I mn){
 array<J,7> z;
 Vec c;
 for(int i=0;i<7;i++){
  auto [x,y]=box[i];
  z[i].v=A(val(x,G*M).l,val(y,G*M).h);
  z[i].g[i]=1;
  c[i]=val(x+y,2*G*M);
 }
 J r=Model<J>(z).eval();
 if(W(mn)+64*W(r.v.l)>=0){cr++;return true;}
 A ctr=Model<A>(c).eval();
 // Affine MVT estimate at each normalized Bernstein knot.
 I offsets[7][9];
 for(int i=0;i<7;i++){
  auto [x,y]=box[i];
  for(int k=0;k<nb[i];k++){
   int n=nb[i]-1;int j=2*k-n;
   A off=j==0?A(0):val((y-x)*abs(j),2*n*G*M);
   offsets[i][k]=narrow(64*W((r.g[i]*(j<0?-off:off)).l)); assert(abs(offsets[i][k])<=(I(1)<<55));
  }
 }
 assert(abs(ctr.l)<=(I(1)<<49)); int t=0;
 for(int i=0;i<9;i++)for(int j=0;j<8;j++)for(int k=0;k<7;k++)for(int l=0;l<6;l++)for(int m=0;m<5;m++)for(int r=0;r<4;r++){
  I a=64*ctr.l+offsets[0][i]+offsets[1][j]+offsets[2][k]+offsets[3][l]+offsets[4][m]+offsets[5][r];
  for(int n=0;n<8;n++)if(b[t++]+a+offsets[6][n]<0)return false;
 }
 af++;return true;
}
void split(const I* b, I* l,I* r, int j){
 int n=nb[j],stride=1;
 for(int i=j+1;i<7;i++)stride*=nb[i];
 for(int m=0;m<L;m+=stride*n){
  copy(b+m,b+m+n*stride,l+m);
  for(int k=0;k<n;k++){
   copy(l+m+(n-1)*stride,l+m+n*stride,r+m+(n-1-k)*stride);
   for(int i=m+n*stride-1;i>=m+(k+1)*stride;i--)l[i]=(l[i]+l[i-stride])>>1;
  }
 }
}
void go(const I*b,Box box,int depth){
 calls++;md=max(md,depth);if(calls%10000==0)fprintf(stderr,"calls %ld depth %d inner %ld sgn %ld cr %ld af %ld\n",calls,md,inner,sgn,cr,af);

 I mn=*min_element(b,b+L);
 if(mn>=0){sgn++;return;}
 int j=-1;I best=0;bool in=true;
 for(int i=0;i<7;i++){
  auto [lo,hi]=box[i];I r=750;
  if(lo<(center[i]-r)*G||hi>(center[i]+r)*G)in=false;
  I score=(hi-lo)*(i==6?5:i==5?5:4);
  if(score>best){best=score;j=i;}
 }
 if(in){inner++;return;}
 if(bound(b,box,mn))return;
 assert(j>=0&&depth<150); auto [x,y]=box[j];assert((y-x)%2==0&&y>x);
 unique_ptr<I[]> buf(new I[2*L]);I *l=buf.get(),*r=buf.get()+L;
 split(b,l,r,j);I mid=(x+y)/2;
 box[j]={x,mid};go(l,box,depth+1);
 box[j]={mid,y};go(r,box,depth+1);
}
int main(){
 static I b[L];assert(fread(b,sizeof(I),L,stdin)==L&&fgetc(stdin)==EOF&&feof(stdin)&&!ferror(stdin));
 for(I x:b)assert(x>=-(I(1)<<60)&&x<=(I(1)<<60));
 Box box;
 for(int i=0;i<7;i++)box[i]={(center[i]-2600100)*G,(center[i]+2600100)*G};
 go(b,box,0);
 printf("PASS %ld depth %d inner %ld sgn %ld cr %ld af %ld\n",calls,md,inner,sgn,cr,af);
}
