// k6: directed dyadic subdivision of each six-variable coefficient tensor.
#include <array>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <ctime>
#include <cstdint>
#include <limits>
#include <cassert>
#include <omp.h>
#ifdef NDEBUG
#error Assertions required
#endif
#if __cplusplus < 202002L
#error C++20 arithmetic shifts required
#endif
using namespace std;
using I=int64_t;
using W=__int128;
constexpr int dims[]= {8,7,6,5,4,7};
constexpr int N=8*7*6*5*4*7, F=6*6*5*4;
constexpr int S=1<<24;
constexpr int targetLo[6]={3,4,4,4,4,4},targetHi[6]={8,12,12,12,12,8};
using V=vector<I>;
using T=array<int,6>;
using Pair=pair<I,int>;
struct Workspace{
 V bestL,bestR,auxL,auxR,aux;
 Workspace():bestL(N),bestR(N),auxL(N),auxR(N),aux(N){}
};
template<int D,int M>
Pair trial(const I* p,I* L,I* R,I* aux){
 // Forward de Casteljau (power-of-two flooring).
 for(int h=0;h<N;h+=D*M){
  for(int s=0;s<M;s++){
   L[h+s]=p[h+s];R[h+(D-1)*M+s]=p[h+(D-1)*M+s];
  }
  for(int s=0;s<(D-1)*M;s++)aux[s]=(p[h+s]+p[h+s+M])>>1;
  for(int i=1;i<D;i++){
   for(int s=0;s<M;s++){
    L[h+i*M+s]=aux[s];R[h+(D-1-i)*M+s]=aux[(D-1-i)*M+s];
   }
   for(int s=0;s<(D-1-i)*M;s++)aux[s]=(aux[s]+aux[s+M])>>1;
  }
 }
 I l=0,r=0;int c=0;
 for(int j=0;j<N;j++){
  l=min(l,L[j]);r=min(r,R[j]);c+=int(L[j]<0)+int(R[j]<0);
 }
 return {l+r,-c};
}
Pair trial(int j,const V& p,Workspace& w){
 auto q=p.data();auto a=w.auxL.data(),b=w.auxR.data(),c=w.aux.data();
 switch(j){
 case 0:return trial<8,7*6*5*4*7>(q,a,b,c);
 case 1:return trial<7,6*5*4*7>(q,a,b,c);
 case 2:return trial<6,5*4*7>(q,a,b,c);
 case 3:return trial<5,4*7>(q,a,b,c);
 case 4:return trial<4,7>(q,a,b,c);
 default:return trial<7,1>(q,a,b,c);
 }
}
struct Proof{
 vector<Workspace> nodes;
 bool inner;
 long count=0,skipped=0;int maxdepth=0;int idx=0;
 Proof(){nodes.reserve(70);}
 bool prove(const V& p,T lo,T hi,int d){
  if(*min_element(p.begin(),p.end())>=0)return true;
  maxdepth=max(maxdepth,d);count++;
  if(inner){
   bool good=true;
   for(int i=0;i<6;i++)good=good&&lo[i]>=targetLo[i]*(S/64)&&hi[i]<=targetHi[i]*(S/64);
   if(good){skipped++;return true;}
  }
  if(d>=68||count>5000){
   #pragma omp critical
   {
    fprintf(stderr,"undecided %d: depth=%d count=%ld min=%ld ",idx,d,count,*min_element(p.begin(),p.end()));
    for(int j=0;j<6;j++)fprintf(stderr,"[%d,%d]",lo[j],hi[j]);
    fprintf(stderr,"\n");fflush(stderr);
   }
   return false;
  }
  if(d>=int(nodes.size()))nodes.emplace_back();
  auto& w=nodes[d];
  int best=-1; Pair top={numeric_limits<I>::min(),0};int len=-1;
  for(int j=0;j<6;j++){
   int nw=hi[j]-lo[j];if(nw<2)continue;
   Pair score=trial(j,p,w);
   if(score>top||(score==top&&nw>=len)){
    best=j;top=score;len=nw;
    w.bestL.swap(w.auxL);w.bestR.swap(w.auxR);
    if(score.second==0)return true;
   }
  }
  if(best<0)return false;
  T L=hi,R=lo;
  L[best]=R[best]=(lo[best]+hi[best])/2;
  return prove(w.bestL,lo,L,d+1)&&prove(w.bestR,R,hi,d+1);
 }
 bool run(const V& p,int i,bool b){
  count=skipped=maxdepth=0;idx=i;inner=b;
  T L{},H;H.fill(S);
  return prove(p,L,H,0);
 }
};
int main(){
 double t=omp_get_wtime();
 V input(N*F);
 for(int block=0;block<25;block++){
  if(fread(input.data(),sizeof(I),N*F,stdin)!=N*F)return 3;
  for(I x:input)if(x<-(I(1)<<61)||x>(I(1)<<61))return 4;
  long count=0,skipped=0;int maxdepth=0;int bad=0;
  #pragma omp parallel reduction(+:count,skipped,bad) reduction(max:maxdepth)
  {
   Proof pf;V a(N);
   #pragma omp for schedule(dynamic,1)
   for(int it=0;it<F;++it){
    int i=F-1-it;
    std::copy(input.begin()+N*i,input.begin()+N*(i+1),a.begin());
    if(!pf.run(a,i,false))bad++;
    count+=pf.count;skipped+=pf.skipped;maxdepth=max(maxdepth,pf.maxdepth);
   }
  }
  fprintf(stdout,"block=%d nodes=%ld depth=%d defer=%ld failed=%d elapsed=%.2f\n",block,count,maxdepth,skipped,bad,omp_get_wtime()-t);fflush(stdout);
  if(bad>0)return 1;
 }
 if(fgetc(stdin)!=EOF || ferror(stdin))return 5;
 puts("Six-cost relaxed forced majorant globally at most one at K=2367/500.");
}
