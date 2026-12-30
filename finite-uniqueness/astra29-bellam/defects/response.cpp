// Diagnostic. Enclose projected state and response by direct (D4) for
// concrete dyadic staircases. Compare to the bounds used by the uniform proof.
#include "moments.hpp"
namespace moment_ad {
constexpr int binom(int j,int i){
 int b=1;for(int l=0;l<i;l++)b=b*(j-l)/(l+1);return b;
}
struct Seq {
 I m[D+1]{};
 I origin{};
 Seq advance(I q,I a)const{
  I X[D+1]{};I d=a/(q+a);
  for(int j=D-1;j>=0;--j)X[j]=d*(m[j+1]+X[j+1]);
  Seq y;
  y.origin=origin;
  y.m[0]=origin*a/q;
  for(int j=0;j<=D;j++)for(int h=0;h<=j;h++){
   I t=powi(a,j-h)*powi(1-a,h)*m[h]+(h%2?-1:1)*powi(a,j)*X[h];
   y.m[j]=y.m[j]+binom(j,h)*t;
  }
  return y;
 }
};
int check(int n,int pattern){
 double r=9./128;
 std::vector<double>a(n),q(n+1);
 q[0]=r;
 for(int i=0;i<n;i++){
  a[i]=pattern==0?(i<n/2?1:2)/512.:
    pattern==1?(i<n/4?1:i<3*n/4?1.5:2)/512.:1.5/1024.;
  q[i+1]=q[i]+a[i];
 }
 for(int i=0;i<n;i++)need(a[i]<=1./256&&a[i]<=q[i]/32,"test shape");
 double A=q[n]-r;
 Bound base(192,r,A);
 base.amax=base.sek=I(0,1./256);base.bet=I(0,1./32);
 Grid g(base,r,A,4.06,512,0);
 States st(g);
 Seq y,w;
 y.origin=1;w.m[0]=inv(g.Q);
 int count=0;
 for(int i=n;i>=0;i--){
  V sy{},sw{};
  int j=g.endcell(q[i]);
  st.moments(j,q[i],j,sy,sw);
  auto test=[&](I x,I z,int k){
   if(!x.has(z)){
    printf("test m=%d i=%d component=%d ",n,i,k);x.print("bound");z.print("direct");puts("");std::fflush(stdout);
    fail("moment containment");
   }
   count++;
  };
  for(int k=0;k<=D;k++)if(k!=1){
   int ix=k==0?H:k+1;
   test(sy[ix],y.m[k],ix);
   test(sw[ix],w.m[k],ix+100);
  }
  if(i){
   y=y.advance(q[i-1],a[i-1]);
   w=w.advance(q[i-1],a[i-1]);
  }
 }
 return count;
}
}
int main(){
 envcheck();
 int total=0;
 for(int i=0;i<3;i++)total+=moment_ad::check(i==2?384:192,i);
 printf("PASS response and state intervals %d components on 3 dyadic staircases\n",total);
}
