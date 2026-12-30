// Centers are purely heuristic. The gradient of the *actual* function is
// bounded in fixed.py, and inclusion and convexity are separately checked.
#include "local.hpp"
#include <iostream>
#include <iomanip>
using namespace cert;
constexpr double lower = convexity;
bool check_margin(const Target&u,int parts,double margin){
  for(int i=0;i<parts;i++)for(int j=0;j<parts;j++){
    auto t=u;
    t.r=u.r.l+(I(u.r.h)-u.r.l)*I(i,i+1)/parts;
    t.Q=u.Q.l+(I(u.Q.h)-u.Q.l)*I(j,j+1)/parts;
    t.q[0]=t.r;t.q[t.m]=t.Q;
    for(int l=1;l<t.m;l++)t.q[l]=t.q[l-1]+t.a[l-1];
    for(int l=t.m-1;l>0;--l)t.q[l]=cut(t.q[l],t.q[l+1]-t.a[l]);
    Tube h=t.tube();Dense d(t.m);d.compute(h);Verify v(t.m);
    for(int l=0;l<t.m+2;l++)d.A[l][l]-=I(margin);
    if(!v.check(d))return false;
  }
  return true;
}
template <int N>
void seed_point(int m){
 Fit<> w(m);w.solve(35);
 Fit<N> z(m);z.r=w.r;z.a=w.a;
 std::vector<double> dir(m+1);
 double last=1;
 for(int it=0;it<200;it++){
   z.gradient();
   auto &g=z.g;
   std::vector<double> y(m),u(m);
   double mean=0,tot=0;
   for(int i=m-1;i>=0;i--){
     y[i]=(i+1==m?0:y[i+1])+g[i+1];
     u[i]=1/(8.+.19/(z.q[i]*z.q[i]));
     mean+=u[i]*y[i];tot+=u[i];
   }
   mean/=tot;
   double p=g[0]+y[0]-mean;
   double dr=(p+mean)*.018,dQ=(mean+11*dr)*.092;
   dr=(p+11*dQ)/65;
   double slope=p*dr+mean*dQ;
   std::vector<double> v(m+1);v[0]=dr;
   for(int i=0;i<m;i++){
     v[i+1]=u[i]*(y[i]-mean)+(dQ-dr)*u[i]/tot;
     slope+=u[i]*(y[i]-mean)*(y[i]-mean);
   }
   if(slope<1e-30)break;
   double rate=it&&it%6?min(.20,slope/last):0.;
   last=slope;
   for(int i=0;i<=m;i++)dir[i]=v[i]+rate*dir[i];
   z.r-=.46*dir[0];for(int i=0;i<m;i++)z.a[i]-=.46*dir[i+1];
 }
 std::cout << m << ' ' << std::hexfloat << z.r;
 for(double v:z.a)std::cout<<' '<<v;
 std::cout<<std::endl;
}
void include(int m,I r,const std::vector<I>&a){
 I q=r,B=0,last=0;
 for(auto x:a){
    require(x.l>0&&x.h<1&&x.l>=last.h,"ordered");
    q+=x;B+=sq(x);last=x;
 }
 if(m<200){
   auto t=m<12?Target(m,.001,.0035,.023,.006):Target(m,.0005,.002,.03,.01);
   require(r.subset(t.r)&&q.subset(t.Q),"endpoint target");
   for(int j=0;j<m;j++)require(a[j].subset(t.a[j]),"shape target");
   require(check_margin(t,m<12?3:1,lower),"strong convexity");
   // The Python verifier checks the exact witness odds against [t.K.lo,t.K.hi].
   // K0 can exceed the first computed upper by rounding. We print exact endpoints.
   std::printf("%d %a %a %a %a\n",m,t.K.l,t.K.h,(t.Q-t.r).l,lower);
 }else{
   require(r.subset({.0605,.0777})&&q.subset({.6122,.6618}),"large endpoints");
   require(B.h<=.00256&&last.h<=.01124&&(r-.25*(q-.64)).subset({.06714,.07252}),"large shape");
   std::printf("%d %a %a %a %a\n",m,4.0378,4.05576,(I(.6122)-.0777).l,lower);
 }
 std::fflush(stdout);
}
int main(int argc,char**argv){
 if(argc>1){
   for(int l=1;l<argc;l++){
     int m=std::atoi(argv[l]);
     if(m<20)seed_point<20>(m);
     else if(m<120)seed_point<14>(m);
     else if(m<600)seed_point<10>(m);
     else seed_point<7>(m);
   }
   return 0;
 }
 int m;
 while(std::cin>>m){
   require(m>=7,"m");
   auto get=[](){
     std::string s;std::cin>>s;
     char* p=nullptr;double x=std::strtod(s.c_str(),&p);
     require(p!=s.c_str()&&*p=='\0'&&std::isfinite(x),"coordinate");
     return I(x);
   };
   I r=get();
   std::vector<I>a(m);for(I &z:a)z=get();
   include(m,r,a);
 }
}
