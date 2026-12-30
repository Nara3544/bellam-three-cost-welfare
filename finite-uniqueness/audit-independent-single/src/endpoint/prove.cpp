#include "endpoint/form.hpp"
using namespace endpoint;
using Box=std::array<I,3>;
struct Counter {
 long long nodes=0,kept=0,killed=0,ker=0,bad=0,slices=0,nt=0;
 int depth=0,ds=0;
} cnt;
bool narrow(Box&z){
 auto&[r,S,x]=z;
 for(int j=0;j<2;j++){
  double m=max({(I(7)/20).l,(I(63)/200+.5*r).l,(I(27)/100+I(73)/100*r).l});
  if(!S.low(m)||!S.high((I(11)/10-x).h)||!x.high((I(11)/10-S).h))return false;
  I b=expI(I(S.l)+x.l)-1;
  I rl=(b-S.l)/(I(109)/25-b);
  if(!r.low(rl.l))return false;
  I xmax=logI(1+(I(109)/25*r.h+S.l)/(1+I(r.h)))-S.l;
  if(!x.high(xmax.h))return false;
 }
 return true;
}
long long leaves;
bool cover(const Proof&p,const Box&z,I s,int dep=0){
 cnt.ds=max(cnt.ds,dep);
 if(s.wid()<=.98*s.l){
   cnt.nt++;
   double factor=(z[0]*(1-s)-.5*s).h<=0?1:1.25;
   if(p.depths(A(s,3),factor,pd)){leaves++;return true;}
   if(dep>=13||s.wid()<=.008*s.l)return false;
 }
 return cover(p,z,{s.l,s.mid()},dep+1)&&cover(p,z,{s.mid(),s.h},dep+1);
}
bool test(Box z){
 auto [r,S,x]=z;
 Core o(A(r,0),A(S,1),A(x,2));
 I s((I(r.l)/(I(r.l)+S.h)).l,1.);
 leaves=0;
 for(I k:{I(109)/25,I(403)/100}){
   Proof a(o,k,true),b(o,k,false);
   if(!a.kernel()||!b.kernel()){cnt.ker++;return false;}
   if(!cover(a,z,s)||!cover(b,z,s)){cnt.bad++;return false;}
 }
 cnt.slices+=leaves;
 return true;
}
void dfs(Box z,int dep=0){
 cnt.nodes++;cnt.depth=max(cnt.depth,dep);
 if(!narrow(z)){cnt.killed++;return;}
 auto [r,S,x]=z;
 double scores[3]={r.wid()/r.l,1.5*S.wid()/S.l,x.wid()/(x.l+.32*S.l*S.l)};
 int axis=std::max_element(scores,scores+3)-scores;
 if(scores[axis]<.28&&test(z)){cnt.kept++;return;}
 if(dep>=52){for(auto&v:z)v.print();puts("");std::fflush(stdout);fail("endpoint");}
 I h=z[axis];
 z[axis]={h.l,h.mid()};dfs(z,dep+1);
 z[axis]={h.mid(),h.h};dfs(z,dep+1);
}
int main(){
 envcheck();
 for(int j=0;j<9;j++){
    double v[]={(I(9)/500).l,.02,.025,.035,.05,.08,.12,.18,.25,41./128};
    dfs({I(v[j],v[j+1]),I((I(7)/20).l,(I(11)/10).h),I(0,(I(37)/500).h)});
    auto c=cnt;
    printf("band %d nodes %lld kept %lld excluded %lld kernel_fail %lld depth_fail %lld slices %lld probes %lld depth %d slice_depth %d\n",
        j+1,c.nodes,c.kept,c.killed,c.ker,c.bad,c.slices,c.nt,c.depth,c.ds);
    std::fflush(stdout);
 }
 auto c=cnt;
 need(c.nodes+9==2*(c.kept+c.killed),"tree");
 printf("PASS arbitrary tails K=403/100,109/25 major and beta=1/4 nodes %lld kept %lld excluded %lld slices %lld depth %d slice_depth %d\n",
        c.nodes,c.kept,c.killed,c.slices,c.depth,c.ds);
}

