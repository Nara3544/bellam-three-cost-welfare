#include "aggregate.hpp"
#include "locate.hpp"
#include "direct.hpp"
namespace allstation {
constexpr int tail=36;
Chamber initial(int m,bool finite){
 Chamber b{};
 b.r=I(.0149,.401);b.A=I(.269,m==2?.64:.901);b.x=I(0,.25);
 b.K=I(m>=7?(I(91)/20).l:1.,7.5);
 b.m=finite?m:0;
 return b;
}
struct Unbounded {
 long nodes=0,leaves=0;int depth=0;
 bool exclude(Chamber& b){
  for(int i=0;i<3;i++){
   if(!b.band(tail,false))return true;
   I J=sq(b.A)/2-b.r*b.A+sq(b.r)*logI(1+b.A/b.r);
   I G=b.A+pospart((.5-b.A/6)*(J-b.x)-b.x*(b.h-1)); // lower bound only
   if(!b.K.high(((b.C+b.d*(b.h-1))/G.l).h))return true;
  }
  return false;
 }
 void visit(Chamber b,int d=0){
  ++nodes;depth=max(depth,d);
  if(exclude(b)){++leaves;return;}
  need(d<28,"unbounded exclusion depth");
  Chamber c=b;
  if(b.A.wid()>=4*b.r.wid())c.A.l=b.A.h=b.A.mid();else c.r.l=b.r.h=b.r.mid();
  visit(b,d+1);visit(c,d+1);
 }
 void run(){
  visit(initial(tail,false));
  need(2*leaves==1+nodes,"unbounded cover");
  printf("PASS exclude m>=%d nodes=%ld leaves=%ld depth=%d\n",tail,nodes,leaves,depth);
 }
};
struct Search:Location{
 double goal=.00014;
 int calls=0,maxdepth=0;
 long branches=0,discard=0;
 explicit Search(int m):Location(m){}
 bool cond(Chamber& b){
  Tuple a={b.r,b.A,b.v,b.u,b.v,b.h-1};
  Bounds out;out.X=b.x;out.K=b.K;
  if(!reduce(a,out,last,n,true))return false;
  b.r=a[0];b.A=a[1];b.u=a[3];b.v=a[4];b.h=1+a[5];b.K=out.K;b.x=out.X;
  return true;
 }
 bool sharper(Mesh& mesh){
  auto &b=mesh.z;
  I G=b.A;
  for(int i=0;i<n;i++)G=G+mesh.a[i]*mesh.E[i+1];
  if(!b.K.cut((b.C+b.d*mesh.H[0])/G))return false;
  if(!b.h.cut(1+(b.K*G-b.C)/b.d))return false;
  return cond(b);
 }
 void visit(Mesh mesh,int level){
  maxdepth=max(maxdepth,level);need(level<60,"interior cover depth");
  ++calls;auto &b=mesh.z;
  if(!b.band(n,true,false)||!cond(b)){++discard;return;}
  double size=max(4*b.r.wid(),b.A.wid());
  bool full=size<.002;
  int maxstep=size>.008?3:size>.002?5:size>goal?6:17;
  for(int i=0;i<maxstep;i++){
   ++iter;
   if(!mesh.step(full)||!sharper(mesh)){++discard;return;}
  }
  if(max(4*b.r.wid(),b.A.wid())<=goal&&n<7){add(mesh);return;}
  int k=0;double kmax=0;
  double scale=n<7?.07:.65;
  double scores[]={4*b.r.wid(),b.A.wid(),scale*n*b.u.wid(),scale*n*b.v.wid(),.02*scale*b.K.wid()};
  for(int i=0;i<5;i++)if(scores[i]>kmax){kmax=scores[i];k=i;}
  ++branches;
  Mesh second=mesh;
  I* l[]={&b.r,&b.A,&b.u,&b.v,&b.K};
  auto& g=second.z;
  I* h[]={&g.r,&g.A,&g.u,&g.v,&g.K};
  double mid=l[k]->mid();
  need(l[k]->l<mid&&mid<l[k]->h,"mesh subdivision");
  l[k]->h=h[k]->l=mid;
  visit(std::move(mesh),level+1);visit(std::move(second),level+1);
 }
 void begin(Chamber b){
  ++nodes;
  if(!b.band(n,true)||!cond(b)){++discard;return;}
  if(max(4*b.r.wid(),b.A.wid())<=.035){
   Mesh z(b,n);
   if(z.init()){++boxes;visit(std::move(z),0);}else ++discard;
   return;
  }
  ++branches;
  Chamber c=b;
  if(b.A.wid()>=4*b.r.wid())c.A.l=b.A.h=b.A.mid();else c.r.l=b.r.h=b.r.mid();
  begin(b);begin(c);
 }
 void run(){
  begin(initial(n,true));
  need(leaf+discard==branches+1&&nodes+calls-boxes==2*branches+1,"full interval cover");
  printf("PASS %s m=%d nodes=%ld kept=%ld iter=%ld depth=%d",n>=7?"exclude":"direct",n,nodes+calls-boxes,leaf,iter,maxdepth);
  if(n>=7){
   need(leaf==0,"K >= 91/20");
  }else{
   need(leaf>0,"nonempty");
   direct::V z{};
   z[0]=out.z.r;z[n+1]=out.z.K;
   for(int i=0;i<n;i++)z[i+1]=out.a[i];
   for(int j=0;j<10;j++)direct::narrow(n,z);
   double p=direct::pd(n,z,1.5);
   need(p>8,"direct Hessian");
   printf(" pivot=%.12g ",p);
   for(int i=0;i<=n+1;i++){
    need(z[i].wid()<2.e-12,"width");
    z[i].print(i==0?"r=":i==n+1?"K=":"a=");
   }
  }
  puts("");fflush(stdout);
 }
};
}
int main(){
 envcheck();
 allstation::Unbounded{}.run();
 for(int m=2;m<allstation::tail;m++)allstation::Search(m).run();
 printf("PASS direct m=2..6 and exclude K>=91/20 for all m>=7\n");
}
