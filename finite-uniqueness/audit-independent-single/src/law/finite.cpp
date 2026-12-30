// CDF crossings of the two optimal marginals against their continuous limits.
// See CROSSING.md. No enumeration of the buyer atoms is needed.
#define VALUES_LIBRARY
#include "../values.cpp"
#include <fstream>
#include <sstream>
#include <string>
namespace law {
std::vector<Vec> small(){
 std::vector<Vec> x(7);std::ifstream in("small/coordinates.csv");std::string row;
 need((bool)std::getline(in,row),"small table");
 while(std::getline(in,row)){
  std::istringstream s(row);std::string tok[5];
  for(auto &y:tok)need((bool)std::getline(s,y,','),"small columns");
  int m=std::stoi(tok[1]);need(1<=m&&m<=7,"m");
  if(m>=7||tok[2]=="K"||tok[2]=="gamma")continue;
  int i=x[m].size();
  need(tok[2]==(i?"a"+std::to_string(i):"r"),"small names");
  auto u=[](std::string y){
   need(y.size()==52&&y.substr(0,2)=="0."&&y.find_first_not_of("0123456789",2)==std::string::npos,"small decimal");
   return double(std::stoll(y.substr(2,15)));
  };
  x[m].push_back(I(u(tok[3]),u(tok[4])+1)/1.e15);
 }
 for(int m=1;m<=6;m++)need((int)x[m].size()==m+1,"small row count");
 return x;
}
Vec moments(const Vec&a,const Vec&q){
 int m=a.size()-1;
 // nu is the measure without the root. v[j]=nu_i(t^j).
 int d=m<15?26:m<48?16:m<190?11:7;
 Vec M(m+1),v(d+1),x(d+1);
 M[m]=1;
 for(int i=m;i>=1;i--){
  I w=a[i],b=w/q[i],beta=w/q[i-1],p=1,h=1;
  need(w.l>0&&w.h<.33&&b.h<.65,"width");
  // x[j] = integral t^j a t/(q_i-a t) d nu_i(t).
  x[d]=I(0,(beta*v[d]).h);
  for(int j=d-1;j>=0;--j)x[j]=b*(v[j+1]+x[j+1]);
  for(int j=0;j<=d;j++){v[j]=p*v[j];p=p*(1-w);}
  // binomial translation by w; update x to its finite differences.
  for(int r=0;r<d;r++)for(int l=d;l>r;l--)v[l]=v[l]+w*v[l-1];
  for(int j=0;j<=d;j++){
   v[j]=nonneg(v[j]+h*nonneg(x[0]));
   h=h*w;
   for(int l=0;l<d-j;l++)x[l]=x[l]-x[l+1];
  }
  v[0]=v[0]+beta;M[i-1]=1+v[0];
 }
 return M;
}
struct Test {
 // A coarse enclosure from the 4-variable root check in differences/initial.hpp.
 I r=I(678725052129.0,678725052131.0)/1.e13;
 I Q=I(6403607402130.0,6403607402132.0)/1.e13;
 I M0=1+hc(r,Q),C=(1+r)*expI(Q-r);
 I prev=1;
 double low[7];
 long long cases[7]{};
 int worst[7]{},rank[7]{};
 Test(){for(double&x:low)x=1000;}
 void check(int j,int m,int i,I v){
  if(v.l<low[j]){low[j]=v.l;worst[j]=m;rank[j]=i;}
  cases[j]++;
 }
 void run(Vec a,const Guess*center=nullptr,double radius=0){
  int m=a.size()-1;
  Vec q(m+1),p(m+1);q[0]=a[0];p[0]=inv(1+q[0]);
  for(int i=1;i<=m;i++){
   q[i]=q[i-1]+a[i];p[i]=p[i-1]*(1-a[i]);
  }
  Vec M=moments(a,q);
  if(m>=600){
   need(center&&q[0].l>.066&&q[m].h<.65,"tail Lipschitz domain");
   Vec z(m+1),y(m+1);
   for(int i=0;i<=m;i++){
    z[i]=I((*center)[i]);y[i]=i?y[i-1]+z[i]:z[0];
    need(a[i].has(z[i])&&(!i||a[i].h<.0014),"center and widths");
   }
   Vec yM=moments(z,y);
   I err=230*root(I(m+1))*radius;
   for(int i=0;i<=m;i++)need(M[i].cut(yM[i]+ball(err.h)),"mass intersection");
  }
  auto cm=[&](I u){return (1+hc(r-logI((1+r)*u),Q))/M0;};
  I X=inv(p[m]),alpha=inv(M[0]);
  need((a[0]-r).l>0&&X.h<C.l,"endpoints");
  check(0,m,0,(C-X)*m);
  check(1,m,0,(X-C*(1-a[1]))*m);
  check(2,m,0,(alpha-inv(M0))*m);
  if(m>1)check(3,m-1,0,(prev-alpha)*m*(m-1));
  prev=alpha;
  for(int i=1;i<=m;i++){
   I mid=p[i-1]*(1-a[i]*p[m]/p[i]);
   check(4,m,i,(cm(p[i-1])-(M[i-1]-a[i]/q[i-1])/M[0])*m);
   check(5,m,i,(M[i]/M[0]-cm(mid))*m);
   check(6,m,i,(X-C*(1-a[i]))*m);
  }
 }
 void print(){
  const char*names[]={"C","seller-min","alpha","alpha-step","buyer-up","buyer-down","seller-all"};
  for(int j=0;j<7;j++)
    std::printf("bound %s cases=%lld min=%.15g at m=%d i=%d\n",names[j],cases[j],low[j],worst[j],rank[j]);
  std::fflush(stdout);
 }
};
}
#ifndef ASTRA_LAW_LIBRARY
int main(int argc,char**argv){
 envcheck();int last=argc>1?std::atoi(argv[1]):2500;
 need(last>=7&&last<=2500,"law range");
 law::Test t;auto x=law::small();
 for(int i=1;i<=6;i++)t.run(x[i]);
 Outer outer;
 for(int m=7;m<=last;m++){
    Guess z;Value u(m,outer,&z);Vec a(m+1);
    need(u.loc<1.e-9,"coordinate error");
    for(int j=0;j<=m;j++)a[j]=I(z[j])+ball(u.loc);
    t.run(a,&z,u.loc);
    if(m%250==0){std::printf("through %d\n",m);std::fflush(stdout);}
 }
 t.print();
 for(double x:t.low)need(x>.0001,"positive minimum margin");
 std::printf("PASS finite laws m=1..%d\n",last);
}
#endif
