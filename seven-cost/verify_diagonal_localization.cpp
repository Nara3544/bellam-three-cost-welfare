// Recompute outward-rounded Bernstein coarse localization for the seven-cost diagonal.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <cstdlib>
#include <vector>
#include <limits>
#include <omp.h>
#if __cplusplus < 202002L
#error C++20 arithmetic shifts are required
#endif
using namespace std;
using I=int64_t;
using V=vector<I>;
struct Slot {
 V l,r;
 Slot(int n):l(n),r(n){}
};
constexpr I DEN=I(1)<<32;
constexpr I center[7]={5630308,7157420,8265670,9060784,9686575,10241737,8667352};
constexpr I radius=2600000,unit=100000000;
using Box=array<pair<I,I>,7>;
struct Proof {
 int n,d;const int* sz;const int* stride;
 V l,r,t;
 vector<Slot> nodes;
 long long count=0,inner=0,sign=0;
 int mx=0;
 Proof(int n,int d,const int* sz,const int* stride):n(n),d(d),sz(sz),stride(stride),l(n),r(n),t(n){nodes.reserve(130);}
 pair<I,int> trial(const I* p,int ax){
  const int m=stride[ax],k=sz[ax];
  I a=0,b=0;int c=0;
  for(int h=0;h<n;h+=k*m){
   memcpy(l.data()+h,p+h,m*sizeof(I));
   memcpy(r.data()+h+(k-1)*m,p+h+(k-1)*m,m*sizeof(I));
   for(int s=0;s<(k-1)*m;s++)t[s]=(p[h+s]+p[h+s+m])>>1;
   for(int i=1;i<k;i++){
    memcpy(l.data()+h+i*m,t.data(),m*sizeof(I));
    memcpy(r.data()+h+(k-1-i)*m,t.data()+(k-1-i)*m,m*sizeof(I));
    for(int s=0;s<(k-1-i)*m;s++)t[s]=(t[s]+t[s+m])>>1;
   }
  }
  for(int i=0;i<n;i++){
   a=min(a,l[i]);b=min(b,r[i]);c+=(l[i]<0)+(r[i]<0);
  }
  return {a+b,-c};
 }
 bool run(const I* p,Box h,int depth=0){
  if(*min_element(p,p+n)>=0){++sign;return true;}
  bool in=true;
  for(int j=0;j<7;j++){
   if(h[j].first<(center[j]-radius)*DEN/unit||h[j].second>(center[j]+radius)*DEN/unit)in=false;
  }
  if(in){++inner;return true;}
  mx=max(mx,depth);
  if(depth>=122||++count>3000000){for(auto x:h)fprintf(stderr,"%f %f\n",x.first/double(DEN),x.second/double(DEN));fprintf(stderr,"depth %d calls %lld\n",depth,count);return false;}
  if(depth==int(nodes.size()))nodes.emplace_back(n);
  auto &slot=nodes[depth];
  int ax=-1;pair<I,int> top={numeric_limits<I>::min(),-1};
  for(int j=0;j<d;j++){
   auto score=trial(p,j);
   if(score.second==0){sign+=2;return true;}
   if(score>top||(score==top&&ax>=0&&h[j].second-h[j].first>h[ax].second-h[ax].first)){
    ax=j;top=score;l.swap(slot.l);r.swap(slot.r);
   }
  }
  if(ax<0||(h[ax].second-h[ax].first)%2){for(auto x:h)fprintf(stderr,"%f %f\n",x.first/double(DEN),x.second/double(DEN));fprintf(stderr,"axis %d depth %d calls %lld\n",ax,depth,count);return false;}
  auto a=h,b=h;
  a[ax].second=b[ax].first=(h[ax].first+h[ax].second)/2;
  return run(slot.l.data(),a,depth+1)&&run(slot.r.data(),b,depth+1);
 }
};
int main(){
    int sz[7]={9,8,7,6,5,4,8},stride[7];
    int n=1;
    for(int i=6;i>=0;i--){stride[i]=n;n*=sz[i];}
    V input(n);
    if(fread(input.data(),sizeof(I),n,stdin)!=size_t(n)||fgetc(stdin)!=EOF||ferror(stdin))abort();
    for(I v:input)if(v<-(1LL<<61)||v>(1LL<<61))abort();
    Proof pr(n,7,sz,stride);
    Box h;for(auto &t:h)t={0,DEN};
    if(!pr.run(input.data(),h))abort();
    printf("PASS coarse sign %lld inner %lld depth %d internal calls %lld\n",pr.sign,pr.inner,pr.mx,pr.count);
}
