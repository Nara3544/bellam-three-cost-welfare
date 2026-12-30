#include "plus.hpp"
#include <cstdlib>
namespace fixed {
struct Driver {
 Surface s;int id,depth=0,stop=84;long long nodes=0,leaves[3]={},maxnodes=500000000;
 explicit Driver(int id):s(id),id(id){}
 static I& pick(Domain& u,int i) {
    switch(i){case 0:return u.r;case 1:return u.A;case 2:return u.t;default:return u.w;}
 }
 void diagnose(Stage&st,Domain u,int level) {
   std::printf("band=%d last=%d node=%lld depth=%d ",id,int(st.a.last),nodes,level);
   u.r.print("r");u.A.print("A");u.t.print("t");u.w.print("w");std::puts("");
   st.a.q.print("q");st.a.a.print("a");st.a.dlo.print("dl");st.a.dhi.print("dh");st.a.lim.print("wp");std::puts("");
   st.M0.x.print("X");st.M0.g.print("G");st.M0.y.print("Y");std::puts("");
   moving_direct(id,st,false);
 }
 bool go(Domain u,bool end,int lv=0) {
   nodes++;depth=max(depth,lv);
   if(nodes>maxnodes)return false;
   Cell c;
   if(!c.load(u,end)){leaves[0]++;return true;}
   Stage st;st.setup(s,c);
   if(!end&&moving_test(id,st,s)){leaves[1]++;return true;}
   if((end||lv>=42)&&moving_direct(id,st)){leaves[2]++;return true;}
   double b=c.q.l;
   double vals[]={u.r.wid()/(id>=7?.195:min(b,.1)),u.A.wid()*(2.+.07/b),
        u.t.wid()*(.55/b+.65),u.w.wid()*(.6/b+.8)};
   if(end)vals[3]=0.;
   int ax=int(std::max_element(vals,vals+4)-vals);
   I z=pick(u,ax);double split=z.mid();
   if(lv>=stop||!(z.l<split&&split<z.h)){
      diagnose(st,u,lv);return false;
   }
   Domain v=u;pick(u,ax).h=pick(v,ax).l=split;
   return go(u,end,lv+1)&&go(v,end,lv+1);
 }
 bool run(bool end){
   Domain u{s.rbox,join(range(.35),range(1.1)),{0,1},{0,end?1.:.5}};
   return go(u,end);
 }
};
}
int main(int argc,char** argv){
 using namespace fixed;
 checks();
 int a=argc>1?std::atoi(argv[1]):0, b=argc>2?std::atoi(argv[2]):count;
 int sa=argc>3?std::atoi(argv[3]):0,sb=argc>4?std::atoi(argv[4]):2;
 need(argc<=6&&a>=0&&a<b&&b<=count&&sa>=0&&sa<sb&&sb<=2,"driver arguments");
 int status=0;
 for(int i=a;i<b;i++)for(int j=sa;j<sb;j++){
    Driver d(i);
    if(argc>5)d.maxnodes=std::atoll(argv[5]);
    bool ok=d.run(j);
    if(!ok)status=1;
    if(ok)need(d.nodes+1==2*(d.leaves[0]+d.leaves[1]+d.leaves[2]),"binary tree");
    std::printf("%s band=%d end=%d nodes=%lld depth=%d removed=%lld affine=%lld direct=%lld\n",
     ok?"PASS":"inconclusive",i,j,d.nodes,d.depth,d.leaves[0],d.leaves[1],d.leaves[2]);
    std::fflush(stdout);
 }
 return status;
}
