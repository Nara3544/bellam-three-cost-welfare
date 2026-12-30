#include "trace.hpp"
namespace example {
constexpr int M[]={9,12,13,15,30,614,20000},P[]={26000,32480,34280,33336,50980,80001,80200};
struct Test {
 int m,n,k,goal,order;
 I r,a,K,C,w0,N;
 std::vector<I> v;
 J rho,c,Z,Q;
 void load(int index){
   long long r0,a0;
   need(scanf("%d %d %d %lld %lld %d %d",&m,&n,&k,&r0,&a0,&goal,&order)==7,"header");
   need(m==M[index]&&goal==P[index]&&k==((m==15||m==20000)?436:403)&&n>0&&n<m&&n<=1000,"case");
   need(r0>0&&a0>0&&r0<100000000000LL&&a0<100000000000LL&&order>=2&&order<=120,"data");
   N=m-n;r=I(double(r0))/1.e11;a=I(double(a0))/1.e11;K=I(k)/100;
   C=(1+r)*powi(1-a,-n);
   domain(r,a,n,C);
   auto next=[](){int x;need(scanf("%d",&x)==1,"direction data");return I(x)/1.e9;};
   w0=next();
   rho=J(r,(1+r)*w0,(1+r)*sq(w0)*.5);
   I d=1+w0;
   Q=rho+J(0,1,-.5/N);
   for(int i=0;i<n;i++){I w=next();v.push_back(w);d=d+w;Q=Q+width(a,w);}
   c=J(C,C*d,.5*C*sq(d));Z=1+Q-c;
 }
 // Directly enumerate the original two-branch tree, including every zero step.
 // Used only for the small cases as a second computation.
 void tree(const Trace::Result& check){
    if(m>15)return;
    std::vector<J> b(m+1),q(m+1);
    q[0]=rho;
    for(int i=1;i<=m;i++){
       b[i]=i<=m-n?width(0,inv(N)):width(a,v[i-1-(m-n)]);
       q[i]=q[i-1]+b[i];
    }
    J full=c,major=c;
    int leaves=0;
    auto visit=[&](auto self,int i,J t,J u,int depth)->void{
       if(!i){leaves++;return;}
       self(self,i-1,b[i]+(1-b[i])*t,u,depth);
       J at=b[i]*t,den=q[i]-at,w=u*at/den;
       J term=w*(K*den+Z);
       full=full-term;
       if(depth<2)major=major-term;
       self(self,i-1,b[i]*(1-t),w,depth+1);
    };
    visit(visit,m,J(1),J(1),0);
    I value=1-full.z/major.z;
    need(leaves==(1<<m)&&major.z.l>0&&value.l>(I(goal)/1000000).h,"direct lower bound");
    need(check.ratio.meets(value)&&check.full.meets(2*full.z)&&check.major.meets(2*major.z),"direct agreement");
    printf("tree %d leaves %d ",m,leaves);value.print("ratio");puts("");
 }
 void run(){
   Trace t(order,rho,K);
   t.start(Z,N);
   for(auto w:v)t.advance(width(a,w));
   auto y=t.finish();
   need(y.full.l>0&&y.ratio.l>(I(goal)/1000000).h,"finite lower bound");
   printf("m %d n %d K %d target %d D %d ",m,n,k,goal,order);
   t.eta.print("maxeta");y.err.print("error");y.full.print("T");y.major.print("That");y.ratio.print("ratio");puts("");
   tree(y);
 }
};
}
int main(){
 envcheck();
 for(int i=0;i<7;i++){
    example::Test t;t.load(i);t.run();
 }
 int c;
 need(scanf("%d",&c)==EOF,"trailing data");
 puts("PASS seven finite residual bounds, four direct trees");
}
