// Test only. Recover suffix moments by the full two-branch tree and
// incoming derivatives by expanding the original rational recursion.
#include "rectangle.hpp"
using namespace sweep;
namespace {
long checks=0;
void match(I test,I truth,const char*what){
 if(!test.meets(truth)){
    test.print("outer");truth.print("direct");puts("");fflush(stdout);fail(what);
 }
 ++checks;
}
using Five=std::array<I,5>;
struct MeshTest{
 int m;
 I p,r,A,K,Q,d,X;
 Vec a,q,tau;
 Vec c;
 struct S {I h,M,T,F;};
 std::vector<S> ordinary,zero;
 explicit MeshTest(int n,double e):m(n),p(I(1)/m),r(.068+(.151+e)/m),A(0),K(4.038+3.54/m),
     a(m),q(m+1),tau(m+1),c(m),ordinary(m+1),zero(m+1){
   I prod=1;
   q[0]=r;
   for(int i=0;i<m;i++){
     double x=double(i)/m,v=1./m;
     // A perturbation of the cubic reference path. Its stationarity
     // is neither expected nor used in these tests.
     a[i]=v*(.573+(-.453+e)/m)*(.53125+(2*x+v)*.6875-(3*x*(x+v)+v*v)*.21875+e*(1-2*x));
     q[i+1]=q[i]+a[i];A=A+a[i];
     X=X+m*excess(a[i]);prod=prod*(1-a[i]);
   }
   Q=q.back();d=(1+r)/prod-1-Q;
   for(int i=m-1;i>=0;i--){
     tau[i]=a[i]+(1-a[i])*tau[i+1];
     if(i<m-1){
       c[i]=q[i+1]*(inv(a[i])-inv(a[i+1]));
       need(c[i].l>0&&c[i].h<1,"mesh order");
     }
   }
   backward(m,I(1),I(1),true,true);
   backward(m,I(0),I(1),false,false);
 }
 void backward(int n,I t,I weight,bool root,bool usual){
    if(!root){
       auto&h=usual?ordinary[n]:zero[n];
       h.h=h.h+weight;h.M=h.M+weight*t;h.T=h.T+weight*sq(t);h.F=h.F+weight*cube(t);
    }
    if(!n)return;
    int i=n-1;I x=a[i]*(1-t);
    backward(i,t+x,weight,root,usual);
    if(t.h>0)backward(i,x,weight*a[i]*t/(q[i]+x),false,usual);
 }
 Five W(int n,I t,bool unit){
    if(!n)return Five{unit?I(-1):-d,0,0,0,0};
    int i=n-1;I b=a[i],x=b*(1-t);
    Five left=W(i,x+t,unit),right=W(i,x,unit);
    I div=inv(q[i]+x),power=1,neg=1,prev=0,u=0;
    for(int j=0;j<5;j++){
      u=(right[j]-u)*div;
      I v=(u+((!j&&!unit)?K:I(0)))*neg;
      left[j]=power*left[j]+b*(t*v+prev);
      power=power*(1-b);neg=-b*neg;prev=v;
    }
    return left;
 }
 void law(Measure m,S s,I factor=1){
   match(m.h,s.h*factor,"mass");match(m.m,s.M*factor,"mean");
   match(m.t2,s.T*factor,"second");match(m.t3,s.F*factor,"third");
 }
 void run(){
   I U=m*a[0],V=m*a.back();
   Tube b=large_box();
   auto lim=PathCover(b).envelope(r,A,K,p,U,V);
   need(X.h<=lim.xcap,"xcap");
   lim.xcap=X.h;
   for(int i=0;i<m;i++)match(lim.limit(q[i],q[i]-r),m*a[i],"taper");
   Corridor x(lim,128);
   need(x.ok,"corridor");
   Paths path(x);
   need(path.arcs()&&path.possible,"reachable");
   path.build_all();
   match(x.h,1+ordinary[0].h,"root h");match(x.hzero,zero[0].h/Q,"zero h");
   Window z(r,A,K,p);z.X=X;z.U=U;z.V=V;
   Phase phase(z,37);
   std::vector<int> bins(m);
   for(auto&v:phase.u)v.live=false;
   for(int i=0;i<m;i++){
      int k=!i?0:i==m-1?phase.n:1+(37*i)/m;
      bins[i]=k;
      auto&v=phase.u[k];
      need(!v.live,"bin collision");
      v.live=true;v.c=c[i];v.w=m*a[i];v.x=q[i]/v.w;
      v.q=q[i];v.Z=q[i+1];v.pre=q[i]-r;v.left=Q-q[i];v.y=Q-q[i+1];
   }
   need(phase.shape(z)&&phase.center(z)&&phase.front(z)&&phase.rear(z),"time recovery");
   I G=0;
   for(int i=0;i<m;i++)G=G+a[i]*(1+ordinary[i+1].M);
   I hc0=hc(r,Q),gc0=(r-1)*hc0+(1+Q)*logI(Q/r)-A;
   match(hc0+p*z.H,ordinary[0].h,"time root");match(gc0-p*z.G,G,"time gain");
   int j=0;
   for(int i=0;i<m;i++){
      auto&v=phase.u[bins[i]];
      need(v.live,"lost time bin");
      match(v.H,ordinary[i+1].h,"time h");match(v.E,ordinary[i+1].M,"time E");
      match(v.T,ordinary[i+1].T,"time T");match(v.F,ordinary[i+1].F,"time F");
      match(v.tau,tau[i+1],"time tau");
      auto&s=path.v[j];
      auto &cell=x.cell[x.index(((q[i]-r)/A).mid())];
      int k=i==m-1?path.n:x.index(((q[i+1]-r)/A).mid())+1;
      auto it=std::find_if(s.arcs.begin(),s.arcs.end(),[&](auto&e){return e.k==k;});
      need(it!=s.arcs.end()&&path.v[k].complete,"missing edge");
      match(it->a,a[i],"edge");match(it->w,m*a[i],"width");
      match(it->left,(q[i]-r)/A,"from");match(it->right,(q[i+1]-r)/A,"to");
      auto&u=path.v[k];
      I y=Q-q[i+1],Z=q[i+1];
      match(u.tau,tau[i+1],"path tau");
      law(path.law(u,Z,y,true),ordinary[i+1]);
      law(path.law(u,Z,y,false),zero[i+1]);
      law(x.law(Z,y,false),ordinary[i+1]);
      law(x.law(Z,y,true),zero[i+1],inv(Q));
      for(bool unit:{false,true}){
        auto g=path.get(j,it->left,unit);
        auto h=unit?cell.unit:cell.cost;
        for(I t:{I(0),tau[i]/2,tau[i]}){
           auto w=W(i,t,unit);
           if(!t.h){
             I R=q[i]*w[1]-w[0];
             match(g.R,R,"graph R");match(h.R,R,"strips R");
             if(!unit)match(v.R,R,"time R");
           }
           match(g.D,-2*w[2],"graph D");match(h.D,-2*w[2],"strips D");
           if(!unit){
              match(v.preD,-2*w[2],"time D");
              match(cell.d1,-6*w[3],"strips D1");match(cell.d2,-24*w[4],"strips D2");
              match(ball(s.cost.d1.h),-6*w[3],"graph D1");match(ball(s.cost.d2.h),-24*w[4],"graph D2");
           }
        }
      }
      j=k;
   }
   need(j==path.n,"endpoint");
   auto w=W(m,I(0),false);
   match(x.last[0].R,Q*w[1]-w[0],"final R");
   auto L=W(m,I(1),false);
   match(L[0],K*G-d*(1+ordinary[0].h),"root value");
   printf("PASS tree m=%d shift=%.4f total comparisons=%ld\n",m,(r.mid()-.068)*m-.151,checks);fflush(stdout);
 }
};
}
int main(int argc,char**argv){
 envcheck();int cap=argc>1?atoi(argv[1]):20;
 int count=0;
 for(int m:{7,8,9,10,11,12,14,16,20})if(m<=cap){
    for(double w:{0.,.002,-.002}){
       if(m>=14&&w!=0)continue;
       MeshTest(m,w).run();++count;
    }
 }
 printf("PASS two terminal laws, time/position graphs, strip estimates, original differentiated trees through order four, cases=%d overlaps=%ld\n",count,checks);
}
