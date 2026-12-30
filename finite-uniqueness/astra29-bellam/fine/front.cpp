#include "end.hpp"
using namespace fine;
struct Work{
 long long count=0,cut=0,leaf=0;
 double score=1e6,diag=1e6;
 int depth=0;
 I k,b;
 bool major;
 Work(I K,I B,bool t):k(K),b(B),major(t){}
 bool proof(I r,I l){
  if(r.wid()>.05*r.l||l.wid()>.05*l.l)return false;
  auto h=end(A(r,0),A(l,1),k,b,major);
  I rr=h.rr.range(),qq=h.qq.range();
  if(rr.l<=0||qq.l<=0)return false;
  I det=(h.rr*h.qq-h.rq*h.rq).range();
  if(det.l<=0)return false;
  score=min(score,det.l);diag=min(diag,min(rr.l,qq.l));return true;
 }
 void cover(I r,I l,int dep=0){
  count++;depth=max(dep,depth);
  if((l.h-I(63)/200-.5*r).h<0||(l.h-I(27)/100-I(73)/100*r).h<0||
      ((1+I(r.h))*(expI(l.l)-1)-l.l-I(109)/25*r.h).l>0){cut++;return;}
  if(proof(r,l)){leaf++;return;}
  if(dep>=44){r.print("r");l.print("l");puts("");std::fflush(stdout);fail("uncovered endpoint box");}
  if(r.wid()/r.l>l.wid()/l.l){
   cover({r.l,r.mid()},l,dep+1);cover({r.mid(),r.h},l,dep+1);
  }else{
   cover(r,{l.l,l.mid()},dep+1);cover(r,{l.mid(),l.h},dep+1);
  }
 }
 void run(){
  cover({(I(9)/500).l,41./128},{(I(7)/20).l,(I(11)/10).h});
  printf("PASS endpoints K %.6f beta %.8f major %d nodes %lld discarded %lld kept %lld depth %d lower %.8g diagonal %.8g\n",k.mid(),b.mid(),major,count,cut,leaf,depth,score,diag);
  std::fflush(stdout);
 }
};
int main(){
 envcheck();
 for(I k:{I(403)/100,I(109)/25}){
  Work(k,0,true).run();Work(k,I(91226)/100000,false).run();
 }
}
