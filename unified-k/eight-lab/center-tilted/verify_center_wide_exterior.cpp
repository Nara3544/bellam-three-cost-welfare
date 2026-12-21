// Exact exclusion of stationary own odds at two projected first-five prefix boxes.
#include <array>
#include <iostream>
#include <algorithm>
#include <cstdint>
#include <stdexcept>
using Int=__int128;
using U=std::int64_t;
constexpr U S=U(1)<<42;
U widen(Int x){if(x>INT64_MAX||x<INT64_MIN)throw std::overflow_error("int64"); return U(x);}
U dn(Int x,Int d=S){if(d<=0)throw std::domain_error("denominator");return widen(x>=0?x/d:(x+1)/d-1);}
U up(Int x,Int d=S){if(d<=0)throw std::domain_error("denominator");return widen(x<=0?x/d:(x-1)/d+1);}
struct I{U a,b;
 I():a(0),b(0){}
 explicit I(U x):a(widen(Int(x)*S)),b(a){}
 I(U a,U b):a(a),b(b){if(a>b)throw std::domain_error("bad interval");}
 static I q(U a,U b){return I(dn(Int(S)*a,b),up(Int(S)*a,b));}
};
I operator+(I a,I b){return I(widen(Int(a.a)+b.a),widen(Int(a.b)+b.b));}
I operator-(I a){return I(widen(-Int(a.b)),widen(-Int(a.a)));}
I operator-(I a,I b){return a+(-b);}
I operator*(I a,I b){std::array<Int,4>x{Int(a.a)*b.a,Int(a.a)*b.b,Int(a.b)*b.a,Int(a.b)*b.b};
 auto be=std::minmax_element(x.begin(),x.end());return I(dn(*be.first),up(*be.second));}
I inv(I x){if(x.a<=0)throw std::domain_error("positive denominator unresolved");return I(dn(Int(S)*S,x.b),up(Int(S)*S,x.a));}
I operator/(I x,I y){return x*inv(y);}
I minimum(I x,I y){return I(std::min(x.a,y.a),std::min(x.b,y.b));}
I maximum(I x,I y){return I(std::max(x.a,y.a),std::max(x.b,y.b));}
I point(U x){return I(x,x);}
I lo(I x){return point(x.a);}
I hi(I x){return point(x.b);}
I pos(I x){return maximum(x,I(0));}
I pow(I x,int n){I p(1);for(int j=0;j<n;++j)p=p*x;return p;}
const I one(1),two(2),K=I::q(204903,45097);

#include <vector>
template<typename J> std::pair<J,J> unit(int m,const J s,const std::array<J,6>&p,const std::array<std::array<J,6>,6>&h,const std::array<J,6>&a,const J r){
 auto Q=r+p[m]+s;
 J G(1),H=J(1)/Q;
 for(int j=0;j<m;j++){
   auto z=a[j]*h[m][j]*(1-s),g=a[j]*(1-h[m][j]*(1-s));
   auto [Gc,Hc]=unit<J>(j,z,p,h,a,r);
   G=G+g/Q*Gc;H=H+g/Q*Hc;
 }
 return {G,H};
}

struct Tri {
 I v; I g[3]={};
 Tri(U x=0):v(x){}Tri(I x):v(x){}
 static Tri var(I x,int k){Tri d(x);d.g[k]=one;return d;}
};
Tri operator+(Tri a,Tri b) {
 a.v=a.v+b.v;
 for(int j=0;j<3;j++)a.g[j]=a.g[j]+b.g[j];
 return a;
}
Tri operator-(Tri a){
 a.v=-a.v;
 for(int j=0;j<3;j++)a.g[j]=-a.g[j];
 return a;
}
Tri operator-(Tri a,Tri b){return a+-b;}
Tri operator*(Tri a,Tri b){
 Tri x(a.v*b.v);
 for(int j=0;j<3;j++)x.g[j]=a.g[j]*b.v+a.v*b.g[j];
 return x;
}
Tri iTri(Tri a){
 I v=inv(a.v),w=v*v;
 Tri x(v);
 for(int j=0;j<3;j++)x.g[j]=-w*a.g[j];
 return x;
}
Tri operator/(Tri a,Tri b){return a*iTri(b);}
Tri odds_gap(std::array<I,8> a){
 // *** Supplied boxes now use merged b, not the top v. ***
 std::array<Tri,6> as,p;
 std::array<std::array<Tri,6>,6> h{};
 const Tri r=Tri::var(a[7],2),u=Tri::var(a[5],0),b=Tri::var(a[6],1);
 Tri v=(b-u)/(1-u);
 I qp(1);
 for(int j=0;j<5;j++)qp=qp*(one-a[j]);
 Tri C=(1+r)/(Tri(qp)*(1-b)), A=u+v;Tri G=0,H=0;
 for(int j=0;j<5;j++){as[j]=a[j];p[j+1]=p[j]+as[j];}
 for(int j=0;j<6;j++)for(int i=0;i<j;i++){
   h[j][i]=1;for(int k=i+1;k<j;k++)h[j][i]=h[j][i]*(1-as[k]);
 }
 A=A+p[5];
 for(int j=0;j<5;j++){
   auto [g,hj]=unit<Tri>(j,Tri(0),p,h,as,r);
   G=G+as[j]*g;H=H+as[j]*hj;
 }
 auto [a0,b0]=unit<Tri>(5,Tri(0.0),p,h,as,r);
 auto [a1,b1]=unit<Tri>(5,u,p,h,as,r);
 G=G+u*a0+v*a1;H=H+u*b0+v*b1;
 Tri B=C+(C-1-r-A)*H;
 return B/G-Tri(K);
}

using Box=std::array<I,8>;
I mag(I x) {
    return point(std::max(widen(-Int(x.a)),x.b));
}
I width(I x) {
    return point(widen(Int(x.b)-x.a));
}
struct Count{long impossible=0,inside=0,positive=0,nostat=0,split=0;int depth=0;};
// 'local' uses the inward-rounded endpoints of the already-verified cube.
bool in_interval(I x,I y){return x.a>=y.a&&x.b<=y.b;}
bool invalid(Box b) {
    if(b[5].b<b[4].a)return true;
    I u=b[5],s=b[6],r=b[7];
    if(u.b>=S)return false;
    I v=(s-u)/(one-u);
    if(v.b<=0||v.a>I::q(3,10).b || (u-v).a>0)return true;
    I A=u+v;
    I iq=inv(one-s);
    for(int i=0;i<5;i++){A=A+b[i];iq=iq/(one-b[i]);}
    if(A.a>I::q(403,512).b||A.b<I::q(177,512).a)return true;
    if(((one+r)*(iq-one)-A-K*r).a>0)return true;
    return false;
}
Count exterior(Box b,Box local){
  for(int i=0;i<5;i++){
    if(!in_interval(b[i],local[i]))throw std::runtime_error("outside lower prefix");
  }
  std::vector<std::pair<Box,int>> stack={{b,0}};
  Count R;
  while(!stack.empty()){
      auto [x,d]=stack.back();stack.pop_back();
      R.depth=std::max(R.depth,d);
      if(invalid(x)){++R.impossible;continue;}
      if(in_interval(x[5],local[5])&&in_interval(x[6],local[6])&&in_interval(x[7],local[7])){
          ++R.inside;continue;
      }
      try{
         auto F=odds_gap(x);
         if(F.v.a>0){++R.positive;continue;}
         // F here is own odds minus the fixed comparison level. Bounds on
         // its gradient exclude stationary own odds, not merely stationary F_K.
         if(F.g[0].a>0||F.g[0].b<0||F.g[1].a>0||F.g[1].b<0||F.g[2].a>0||F.g[2].b<0){++R.nostat;continue;}
      }catch(const std::overflow_error&){}catch(const std::domain_error&){}
      if(R.split>=250000||d>=40){
          std::cout<<"UNRESOLVED "<<R.impossible<<" "<<R.inside<<" "<<R.positive<<" "<<R.nostat<<" "<<R.split<<" "<<d<<"\n";
          for(int i=5;i<8;i++)std::cout<<double(x[i].a)/S<<" "<<double(x[i].b)/S<<"\n"; 
          throw std::runtime_error("undecided exterior");
      }
      int j=5;
      for(int i=6;i<8;i++)if(width(x[i]).a>width(x[j]).a)j=i;
      U l=x[j].a,u=x[j].b,m=widen((Int(l)+u)/2);
      if(!(l<m&&m<u))throw std::runtime_error("mesh exhausted");
      auto y=x;
      x[j]=I(l,m);y[j]=I(m,u);
      stack.push_back({y,d+1});stack.push_back({x,d+1});
      if(++R.split%20000==0)std::cout<<"progress "<<R.split<<" depth "<<d<<"\n";
  }
  if(R.impossible+R.inside+R.positive+R.nostat!=R.split+1)throw std::runtime_error("accounting");
  return R;
}
void core() {
    const I u0=I::q(858,10000),v0=I::q(898,10000);
    const Box center={I::q(476,10000),I::q(598,10000),I::q(692,10000),I::q(761,10000),I::q(813,10000),u0,u0+(one-u0)*v0,I::q(833,9167)};
    I small=I::q(1,1250),inner=I::q(3,100);
    Box b=center,local=b,big=b;
    for(int i=0;i<5;i++)b[i]=local[i]=big[i]=I((b[i]-small).a,(b[i]+small).b);
    for(int i=5;i<8;i++)local[i]=I((b[i]-inner).b,(b[i]+inner).a);
    big[5]=I(b[4].a,I::q(3,10).b);
    // B≥v≥u≥a5 and B=1-(1-u)(1-v)≤51/100.
    big[6]=I(b[4].a,I::q(51,100).b);
    big[7]=I(I::q(19,1000).a,I::q(15,64).b);
    using BPair=std::pair<Box,int>;
    std::vector<BPair> ps={{big,0}};
    std::int64_t n=0, out=0,in=0,pz=0,gr=0,spl=0,depth=0;
    while(!ps.empty()){
      auto [y,p]=ps.back();ps.pop_back();
      if(p<5){ int j=p; auto w=y; U l=y[j].a,h=y[j].b,m=widen((Int(l)+h)/2);
        if(!(l<m&&m<h))throw std::runtime_error("prefix mesh exhausted");
        y[j]=I(l,m);w[j]=I(m,h);ps.push_back({w,p+1});ps.push_back({y,p+1});continue; }
      const Count t=exterior(y,local);
      ++n;out+=t.impossible;in+=t.inside;pz+=t.positive;gr+=t.nostat;spl+=t.split;
      depth=std::max(depth,std::int64_t(t.depth));
    }
    if(n!=32||out+in+pz+gr!=spl+n)throw std::runtime_error("aggregated cover mismatch");
    if(out!=14510||in!=3548||pz!=494||gr!=65895||spl!=84415||depth!=25)
      throw std::runtime_error("unexpected CENTER wide replay counts");
    Count z{out,in,pz,gr,spl,int(depth)};
    std::cout<<"PASS exterior radius 1/1250 prefix cells "<<n<<" impossible "<<z.impossible<<" local "<<z.inside
             <<" positive "<<z.positive<<" gradient "<<z.nostat<<" split "<<z.split<<" depth "<<z.depth<<std::endl;
}
int main(){
    core();
}
