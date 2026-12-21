// Standalone checked dyadic replay. Use C++17 with signed __int128.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <stdexcept>
#include <string>
using namespace std;
using U=int64_t; using X=__int128;
constexpr U S=U(1)<<42;
U checked(X x){if(x<INT64_MIN||x>INT64_MAX)throw overflow_error("interval overflow");return U(x);}
U dn(X v,X d=S){if(d<=0)throw domain_error("nonpositive divisor"); X t=v/d,r=v%d;return checked(t-(r<0));}
U up(X v,X d=S){if(d<=0)throw domain_error("nonpositive divisor"); X t=v/d,r=v%d;return checked(t+(r>0));}
struct I{
 U l,h;
 I(U n=0):l(checked(X(n)*S)),h(l){}
 I(U x,U y):l(x),h(y){if(x>y)throw domain_error("empty interval");}
 static I q(U n,U d){return {dn(X(n)*S,d),up(X(n)*S,d)};}
};
I pt(U x){return I(x,x);}
I lo(I x){return pt(x.l);}
I hi(I x){return pt(x.h);}
I operator+(I a,I b){return {checked(X(a.l)+b.l),checked(X(a.h)+b.h)};}
I operator-(I a,I b){return {checked(X(a.l)-b.h),checked(X(a.h)-b.l)};}
I operator*(I a,I b){
 array<X,4> p{X(a.l)*b.l,X(a.l)*b.h,X(a.h)*b.l,X(a.h)*b.h};
 auto m=minmax_element(p.begin(),p.end());return {dn(*m.first),up(*m.second)};
}
I operator/(I a,I b){if(b.l<=0)throw domain_error("nonpositive reciprocal");return a*I(dn(X(S)*S,b.h),up(X(S)*S,b.l));}
I pos(I a){return {max(U(0),a.l),max(U(0),a.h)};}
I sq(I a){return a*a;}
I mn(I a,I b){return {min(a.l,b.l),min(a.h,b.h)};}
I mx(I a,I b){return {max(a.l,b.l),max(a.h,b.h)};}
I root_up(U target){
 if(target<=0)return I(0);
 U l=0,h=max(S,target); const X v=X(target)*S;
 while(l+1<h){ U m=l+(h-l)/2;if(X(m)*m<v)l=m;else h=m; }
 return pt(h);
}
bool test(I p,I Q,I b,I gap){
 I K=I(448146)/100000,L=K+1,A=1-b,a=5*p,C=1/(sq(sq(1-p))*(1-p)),z=A*a-gap;
 if(C.l>(L*z).h||Q.h<=(C*69/200).l)return true;
 const I old=I(454362)/100000,etaOld=I(8)/27,etaNew=I(81)/256;
 const I dc=old-K,e2=etaNew*K*K-etaOld*old*old,e1=etaNew*K-etaOld*old;
 if(dc.l<=0||e1.l<=0||e2.l<=0)throw logic_error("bad transfer constants");
 I abase=C-1-A*a,muu=hi((1-Q)*b);
 if(abase.l>0 && (e2*muu/(lo(abase)+muu)-dc).h<0)return true;
 I d0=C-1-z,h=mx(d0/(L*Q-1),1-A/Q),mu=(1-Q)*h;
 I first(0);
 for(int j=0;j<6;j++){
  h=mx(h,(d0+mu)/(K*Q));
  if(h.l>=b.h||h.l>=(I(1)/5).h)return true;
  I D=1-mu+z-3*C/(5*L)-C/(L*a);
  if(D.h<=0)return true;
  I den=hi(b)-lo(mu);
  if(den.h<=0)return true;
  I factor=C/Q*(1+pos((1-Q)*h)/hi(den));
  I rem=L-factor;
  if(rem.h<=0)return true;
  I H=(factor+C/hi(D))/hi(rem);
  I E=z-Q*h*H;
  if(E.h<=0)return true;
  I B=h*C*(1+H)/(K*hi(E));
  if(B.l>S/4)return true;
  I root=root_up((1-4*B).h);
  first=2*h/(1+root);
  if(first.l>b.h)return true;
  mu=(1-Q)*lo(first);
 }
 I R=Q*b/A,ratio=hi(a)/(lo(R)+hi(a));
 I linear=ratio*gap;
 I G=z+linear+351*A*sq(a)*a/(I(8775)*R/2+2720*a);

 I N=K*pos(1-(Q*h+mu)/hi(b))/Q;
 I Z=pt(max(z.l,(C/L).l));
 // D(z)=1-mu+(2/5-1/a)*z decreases as a<=5/4; Z is a lower z.
 I D=1-mu+2*Z/5-Z/a;
 if(D.h<=0)return true;
 I W=Z/hi(D);
 auto done=[&](){return (C+(d0+mu)*W).l>(K*G+N*(1-Q)*pos(z-Q*first*W)).h;};
 if(done())return true;
 if(abase.l>0 && (e2*muu/(lo(abase)+muu)-e1*mu/(1+A*a)-dc).h<0)return true;
 
 return false;
}
// Closed bisection: widths and tie policy depend only on exact grid units.
struct Counts{U nodes=0,leaf=0,depth=0;};
void run(array<I,4> x,Counts& c,U depth){
 if(++c.nodes>10000000 || depth>90)throw logic_error("unresolved resource bound");
 c.depth=max(c.depth,depth);
 try{if(test(x[0],x[1],x[2],x[3])){++c.leaf;return;}}
 catch(const domain_error&){}
 catch(const overflow_error&){}
 int j=0; const U weight[]={5,1,2,2};
 for(int i=1;i<4;++i)
   if(X(x[i].h-x[i].l)*weight[i]>X(x[j].h-x[j].l)*weight[j])j=i;
 const U l=x[j].l,h=x[j].h,m=l+(h-l)/2;
 if(!(l<m&&m<h))throw logic_error("unresolved dyadic cell");
 auto y=x;x[j].h=m;y[j].l=m;
 run(x,c,depth+1);run(y,c,depth+1);
}
int main(int argc,char **argv){
 if(argc!=2||string(argv[1]).size()!=1||argv[1][0]<'0'||argv[1][0]>'7')return 2;
 const int j=argv[1][0]-'0';
 array<I,4>x{I(S/32,S/4),I((24+j)*S/32,(25+j)*S/32),I(0,19*S/64),I(0,S)};
 Counts c;run(x,c,0);
 if(c.nodes!=2*c.leaf-1)throw logic_error("not a complete binary cover");
 const U expected[8][3]={{5317,2659,27},{1871,936,21},{1011,506,20},{675,338,17},{521,261,17},{447,224,17},{363,182,17},{297,149,17}};
 if(c.nodes!=expected[j][0]||c.leaf!=expected[j][1]||c.depth!=expected[j][2])throw logic_error("count mismatch");
 printf("PASS %d %lld %lld %lld\n",j,(long long)c.nodes,(long long)c.leaf,(long long)c.depth);
}
