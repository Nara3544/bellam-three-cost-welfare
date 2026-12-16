// Recompute the rotated-cone Bernstein test on every slice received.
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
struct Proof {
 static I sign(I x,I y,I z){
  if(x<0||y<0)return min(x,y);
  I s=x+y+z;
  if(s>=0||(__int128)4*x*y>=(__int128)s*s)return 0;
  return s>>4; // negative heuristic only
 }
 bool done(const I* p)const{
  int m=n/3;
  for(int i=0;i<m;i++)if(sign(p[i],p[i+m],p[i+2*m])<0)return false;
  return true;
 }
 int n,d;const int* sz;const int* stride;
 V l,r,t;
 vector<Slot> nodes;
 long long count=0;
 int mx=0;
 Proof(int n,int d,const int* sz,const int* stride):n(n),d(d),sz(sz),stride(stride),l(n),r(n),t(n){nodes.reserve(75);}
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
  for(int i=0;i<n/3;i++){
   I a1=sign(l[i],l[i+n/3],l[i+2*n/3]);
   I b1=sign(r[i],r[i+n/3],r[i+2*n/3]);
   a=min(a,a1);b=min(b,b1);c+=(a1<0)+(b1<0);
  }
  return {a+b,-c};
 }
 bool run(const I* p,int depth=0){
  if(done(p))return true;
  mx=max(mx,depth);
  if(depth>=72||++count>3000000)return false;
  if(depth==int(nodes.size()))nodes.emplace_back(n);
  auto &slot=nodes[depth];
  pair<I,int> top={numeric_limits<I>::min(),-1};
  for(int j=0;j<d;j++){
   auto score=trial(p,j);
   if(score.second==0)return true;
   if(score>=top){
    top=score;l.swap(slot.l);r.swap(slot.r);
   }
  }
  return run(slot.l.data(),depth+1)&&run(slot.r.data(),depth+1);
 }
};
int get(int lo,int hi){
 I x;
 if(fread(&x,sizeof(I),1,stdin)!=1||x<lo||x>hi)abort();
 return int(x);
}
int main(){
 double start=omp_get_wtime();
 int comps=0;long long total=0;
 for(;;){
  int cuts=get(0,64);if(!cuts)break;
  int d=get(1,8),f=get(1,10000);
  int sz[8]{},stride[8]{};
  for(int j=0;j<d;j++)sz[j]=get(2,20);
  int n=1;
  for(int j=d-1;j>=0;j--){
   stride[j]=n;n*=sz[j];if(n>5000000)abort();
  }
  n*=3;
  if(1LL*f*n>200000000)abort();
  V input(n*6);
  long long count=0; int bad=0,mx=0;
  for(int b=0;b<cuts;b++){
   if(f%6)abort();
   for(int idx=0;idx<f;idx+=6){
   if(fread(input.data(),sizeof(I),input.size(),stdin)!=input.size())abort();
   for(auto x:input)if(x<-(1LL<<59)||x>(1LL<<59))abort();
   #pragma omp parallel reduction(+:bad,count) reduction(max:mx)
   {
    Proof pr(n,d,sz,stride);
    #pragma omp for schedule(dynamic,1)
    for(int i=5;i>=0;i--){
     pr.count=0;
     if(!pr.run(input.data()+n*i)){
      #pragma omp critical
      fprintf(stderr,"FAIL cut %d index %d\n",b,i);
      bad++;
     }
     count+=pr.count;mx=max(mx,pr.mx);
    }
   }
   if(bad)abort();
   }
   printf("PASS cone cut %d, cumulative %lld calls max depth %d seconds %.2f\n",b,count,mx,omp_get_wtime()-start);fflush(stdout);
  }
  total+=count;
  printf("PASS composition %d unresolved nodes replayed %lld max depth %d seconds %.2f\n",++comps,count,mx,omp_get_wtime()-start);fflush(stdout);
 }
 if(fgetc(stdin)!=EOF||ferror(stdin))abort();
 printf("PASS %d compositions, total %lld calls with negative initial coefficients\n",comps,total);
}
