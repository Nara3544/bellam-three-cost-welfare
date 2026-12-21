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
const I zero(0),one(1),two(2),K=I::q(204903,45097);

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
struct Tri{
 I v; I g[3]={},H[3][3]={}; 
 Tri(U x=0):v(x){}Tri(I x):v(x){}
 static Tri var(I x,int k){Tri d(x);d.g[k]=one;return d;}
};
Tri operator+(Tri a,Tri b){
 a.v=a.v+b.v;
 for(int i=0;i<3;i++){a.g[i]=a.g[i]+b.g[i];for(int j=0;j<=i;j++)a.H[i][j]=a.H[i][j]+b.H[i][j];}
 return a;
}
Tri operator-(Tri a){
 a.v=-a.v;
 for(int i=0;i<3;i++){a.g[i]=-a.g[i];for(int j=0;j<=i;j++)a.H[i][j]=-a.H[i][j];}
 return a;
}
Tri operator-(Tri a,Tri b){return a+-b;}
Tri operator*(Tri a,Tri b){
 Tri c(a.v*b.v);
 for(int i=0;i<3;i++){
  c.g[i]=a.g[i]*b.v+a.v*b.g[i];
  for(int j=0;j<=i;j++)c.H[i][j]=a.H[i][j]*b.v+a.g[i]*b.g[j]+a.g[j]*b.g[i]+a.v*b.H[i][j];
 }
 return c;
}
Tri iTri(Tri a){
 I V=inv(a.v),W=V*V,Z=two*W*V;
 Tri q(V);
 for(int i=0;i<3;i++){
  q.g[i]=-W*a.g[i];
  for(int j=0;j<=i;j++)q.H[i][j]=Z*a.g[i]*a.g[j]-W*a.H[i][j];
 }
 return q;
}
Tri operator/(Tri a,Tri b){return a*iTri(b);}
Tri all(std::array<I,8> a){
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
 auto [a0,b0]=unit<Tri>(5,Tri(0),p,h,as,r);
 auto [a1,b1]=unit<Tri>(5,u,p,h,as,r);
 G=G+u*a0+v*a1;H=H+u*b0+v*b1;
 return C+(C-1-r-A)*H-Tri(K)*G;
}

/*
  Centered local 3-axis certificate: optimize last split and radial variables over candidate activation domain.
  An exact all-domain option exists by interval endpoints and lower-bound gates; not yet globally covered.
  This pilot tries local prefix width (five dimensions), with fixed center u,b,r bracket covering finite inner box independent of prefix.
*/

using Box=std::array<I,8>;
I mag(I x) {
    return point(std::max(widen(-Int(x.a)),x.b));
}
I width(I x) {
    return point(widen(Int(x.b)-x.a));
}
bool strong(const Tri& f,I mu) {
    const I A=lo(f.H[0][0]-mu), B=lo(f.H[1][1]-mu), C=lo(f.H[2][2]-mu);
    const I d=mag(f.H[1][0]), e=mag(f.H[2][0]), g=mag(f.H[2][1]);
    return A.a>0 && (A*B-d*d).a>0 &&
        (A*B*C-A*g*g-B*e*e-C*d*d-two*d*e*g).a>0;
}
std::pair<long,int> certify(const Box& b,I mu) {
    std::vector<std::pair<Box,int>> todo={{b,0}};
    long leaves=0;
    int depth=0;
    while(!todo.empty()){
       auto [x,d]=todo.back();todo.pop_back();
       depth=std::max(depth,d);
       bool ok=false;
       try { ok=strong(all(x),mu); }
       catch(const std::overflow_error&) {}
       catch(const std::domain_error&) {}
       if(ok){++leaves;continue;}
       if(d>=20 || leaves>500000)throw std::runtime_error("unresolved");
       int j=5;
       for(int i=6;i<8;i++)if(width(x[i]).a>width(x[j]).a)j=i;
       U l=x[j].a,u=x[j].b,m=widen((Int(l)+u)/2);
       if(!(l<m&&m<u))throw std::runtime_error("mesh exhausted");
       auto y=x;
       x[j]=I(l,m);y[j]=I(m,u);
       todo.push_back({y,d+1});todo.push_back({x,d+1});
    }
    return {leaves,depth};
}

// Evaluate first five hazards also as independent variables for safely centered
// inner gradients. Only first and mixed derivatives with the three inner axes
// are needed, but using all ordinary second derivatives keeps the replay simple.
struct Whole{
 I v; I g[8]={},H[8][8]={};
 Whole(U x=0):v(x){}Whole(I x):v(x){}
 static Whole var(I x,int k){Whole d(x);d.g[k]=one;return d;}
};
Whole operator+(Whole a,Whole b){
 a.v=a.v+b.v;
 for(int i=0;i<8;i++){a.g[i]=a.g[i]+b.g[i];for(int j=0;j<=i;j++)a.H[i][j]=a.H[i][j]+b.H[i][j];}
 return a;
}
Whole operator-(Whole a){
 a.v=-a.v;
 for(int i=0;i<8;i++){a.g[i]=-a.g[i];for(int j=0;j<=i;j++)a.H[i][j]=-a.H[i][j];}
 return a;
}
Whole operator-(Whole a,Whole b){return a+-b;}
Whole operator*(Whole a,Whole b){
 Whole c(a.v*b.v);
 for(int i=0;i<8;i++){
  c.g[i]=a.g[i]*b.v+a.v*b.g[i];
  for(int j=0;j<=i;j++)c.H[i][j]=a.H[i][j]*b.v+a.g[i]*b.g[j]+a.g[j]*b.g[i]+a.v*b.H[i][j];
 }
 return c;
}
Whole iWhole(Whole a){
 I V=inv(a.v),W=V*V,Z=two*W*V;
 Whole q(V);
 for(int i=0;i<8;i++){
  q.g[i]=-W*a.g[i];
  for(int j=0;j<=i;j++)q.H[i][j]=Z*a.g[i]*a.g[j]-W*a.H[i][j];
 }
 return q;
}
Whole operator/(Whole a,Whole b){return a*iWhole(b);}
Whole all_jet(Box a){
 std::array<Whole,6> as,p;
 std::array<std::array<Whole,6>,6> h{};
 const Whole r=Whole::var(a[7],7),u=Whole::var(a[5],5),b=Whole::var(a[6],6);
 Whole v=(b-u)/(1-u),qp=1;
 for(int j=0;j<5;j++){as[j]=Whole::var(a[j],j);p[j+1]=p[j]+as[j];qp=qp*(1-as[j]);}
 Whole C=(1+r)/(qp*(1-b)), A=u+v;Whole G=0,H=0;
 for(int j=0;j<6;j++)for(int i=0;i<j;i++){
   h[j][i]=1;for(int k=i+1;k<j;k++)h[j][i]=h[j][i]*(1-as[k]);
 }
 A=A+p[5];
 for(int j=0;j<5;j++){
   auto [g,hj]=unit<Whole>(j,Whole(0),p,h,as,r);
   G=G+as[j]*g;H=H+as[j]*hj;
 }
 auto [a0,b0]=unit<Whole>(5,Whole(0),p,h,as,r);
 auto [a1,b1]=unit<Whole>(5,u,p,h,as,r);
 G=G+u*a0+v*a1;H=H+u*b0+v*b1;
 return C+(C-1-r-A)*H-Whole(K)*G;
}

I mp(I z){return point(widen((Int(z.a)+z.b)/2));}
const int T[3][5]={{-258,-283,-291,-294,-297},{-503,-549,-563,-569,-574},{294,158,112,96,89}};
const I vshift[3]={I::q(-145,10000000),I::q(59,10000000),I::q(147,10000000)};
Box shift(Box ab,Box c){
   for(int j=0;j<3;j++){
      ab[j+5]=c[j+5]+vshift[j];
      for(int k=0;k<5;k++)ab[j+5]=ab[j+5]+I::q(T[j][k],1000)*(ab[k]-c[k]);
   }
   return ab;
}
I target_mean(const Box& whole,const Box& c){
    Box mid=whole;std::array<I,5> dx{};
    for(int i=0;i<5;i++){
        mid[i]=mp(whole[i]);
        dx[i]=mag(whole[i]-mid[i]);
    }
    const Box X=shift(whole,c),pt=shift(mid,c);
    const auto f0=all_jet(pt),fb=all_jet(X);
    I e(0),n2(0);
    for(int k=5;k<8;k++){
        I rad=mag(f0.g[k]);
        for(int j=0;j<5;j++){
          I x=fb.H[k][j];
          for(int t=0;t<3;t++)x=x+I::q(T[t][j],1000)*fb.H[std::max(k,t+5)][std::min(k,t+5)];
          rad=rad+hi(mag(x)*dx[j]);
        }
        n2=n2+rad*rad;
    }
    for(int i=0;i<5;i++){
        I g=f0.g[i];for(int t=0;t<3;t++)g=g+I::q(T[t][i],1000)*f0.g[t+5];
        e=e+mag(g)*dx[i];
        for(int j=0;j<=i;j++){
          I x=fb.H[i][j];
          for(int t=0;t<3;t++){
            x=x+I::q(T[t][j],1000)*fb.H[t+5][i]+I::q(T[t][i],1000)*fb.H[t+5][j];
            for(int u=0;u<3;u++)x=x+I::q(T[t][i],1000)*I::q(T[u][j],1000)*fb.H[std::max(t,u)+5][std::min(t,u)+5];
          }
          e=e+mag(x)*dx[i]*dx[j]/(i==j?two:one);
        }
    }
    return f0.v-e-n2/I(8);
}
void confirm_center(){
    const I u0=I::q(858,10000),v0=I::q(898,10000);
    const Box c={I::q(476,10000),I::q(598,10000),I::q(692,10000),I::q(761,10000),I::q(813,10000),
         u0,u0+(one-u0)*v0,I::q(833,9167)};
    for(int ratio:{1250}){
      const I outer=I::q(1,ratio);
      Box b=c;
      for(int i=0;i<5;i++)b[i]=I((c[i]-outer).a,(c[i]+outer).b);
      const Box x=shift(b,c);
      for(int j=5;j<8;j++)
        if(x[j].a<(c[j]-I::q(3,100)).b||x[j].b>(c[j]+I::q(3,100)).a)throw std::runtime_error("tilt not inside");
      std::vector<std::pair<Box,int>> todo={{b,0}};
      int n=0,dmax=0,k=0; I fl(1000);
      auto goal=I::q(2,1000000);
      while(!todo.empty()){
        auto [x,d]=todo.back();todo.pop_back();
        auto f=target_mean(x,c);
        if(f.a>goal.b){if(f.a<fl.a)fl=f;dmax=std::max(dmax,d);++n;continue;}
        if(k>=50000||d>=25)throw std::runtime_error("unresolved tilted prefix cover");
        int j=0;
        for(int i=1;i<5;i++)if(width(x[i]).a>width(x[j]).a)j=i;
        U l=x[j].a,u=x[j].b,m=widen((Int(l)+u)/2);
        if(!(l<m&&m<u))throw std::runtime_error("mesh exhausted");
        auto y=x;
        x[j]=I(l,m);y[j]=I(m,u);
        todo.push_back({y,d+1});todo.push_back({x,d+1});++k;
      }
      if(n!=k+1 || n!=1813 || k!=1812 || dmax!=14 || fl.a!=8805939LL)
          throw std::runtime_error("CENTER tilted proof counts changed");
      std::cout<<"PASS radius 1/"<<ratio<<" leaves "<<n<<" splits "<<k<<" depth "<<dmax<<" floor "<<fl.a<<"/"<<S<<std::endl;
    }
}
int main(){confirm_center();}
