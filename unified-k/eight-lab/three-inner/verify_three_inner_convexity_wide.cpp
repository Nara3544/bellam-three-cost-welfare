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
   auto [g,hj]=unit<Tri>(j,Tri(0.0),p,h,as,r);
   G=G+as[j]*g;H=H+as[j]*hj;
 }
 auto [a0,b0]=unit<Tri>(5,Tri(0.0),p,h,as,r);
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

I retention(Box center, Box b,I W,I ub,I mu){
    for(int i=5;i<8;i++)b[i]=center[i];
    const auto f0=all_jet(center),fB=all_jet(b);
    I norm2=zero;
    for(int k=5;k<8;k++){
        I rad=mag(f0.g[k]);
        for(int j=0;j<5;j++)rad=rad+hi(mag(fB.H[k][j])*W);
        norm2=norm2+rad*rad;
    }
    
    if((ub*ub*mu*mu-norm2).a<=0)throw std::runtime_error("insufficient inward retention");
    return norm2;
}

void core(int which) {
    const I u0=I::q(858,10000),v0=I::q(898,10000);
    const Box centers[2]={
         {I::q(476,10000),I::q(598,10000),I::q(692,10000),I::q(761,10000),I::q(813,10000),u0,u0+(one-u0)*v0,I::q(833,9167)},
         {I::q(4628405,100000000),I::q(5774758,100000000),I::q(6655780,100000000),I::q(7304271,100000000),I::q(7801693,100000000),I::q(89311401766,1000000000000),I::q(174736768823,1000000000000),I::q(89306577234,1000000000000)}
    };
    I mu(4), outer=I::q(1,1250), inner=I::q(3,100);
    Box b=centers[which];
    for(int i=0;i<8;i++){
        I w=i<5?outer:inner;
        b[i]=I((b[i]-w).a,(b[i]+w).b);
    }
    const I top=(b[6]-b[5])/(one-b[5]);
    if(!(b[0].a>0&&b[5].a>0&&b[7].a>0&&b[5].b<one.a&&b[6].b<one.a&&top.a>0&&top.b<one.a))throw std::runtime_error("physical extension not admissible");
    auto [n,d]=certify(b,mu);
    if(n!=(which==0?4208:4469)||d!=14)throw std::runtime_error("unexpected proof counts");
    std::cout<<"PASS center "<<which<<" leaves "<<n<<" depth "<<d<<" Hessian > 4 I\n";
    I ub=I::q(9,500);
    I norm2=retention(centers[which],b,outer,ub,mu);
    if(norm2.b!=(which==0?22572010924LL:22410859871LL))throw std::runtime_error("unexpected uniform bound");
    std::cout<<"PASS uniform inner gradient squared <= "<<norm2.b<<"/"<<S
             <<"; distance < 9/500\n";
    I w=which==0?I::q(1,20000):I::q(1,2500);
    Box pt=centers[which],small=pt;
    for(int j=0;j<5;j++)small[j]=I((pt[j]-w).a,(pt[j]+w).b);
    I n2=retention(pt,small,w,which==0?I::q(1,500):I::q(9,1000),mu);
    auto f0=all_jet(pt),fb=all_jet(small);
    I e(0);
    for(int i=0;i<5;i++){
        e=e+mag(f0.g[i])*w;
        for(int j=0;j<=i;j++)e=e+mag(fb.H[i][j])*w*w/(i==j?two:one);
    }
    I floor=f0.v-e-n2/(two*mu);
    I flo=which==0?I::q(17,10000000):I::q(13,100000);
    if((floor-flo).a<=0)throw std::runtime_error("residual floor unresolved");
    if(which==1 && floor.a!=601459670LL)throw std::runtime_error("MIXED directed floor changed");
    std::cout<<"PASS positive local min residual > "<<(which==0?"17/10000000":"13/100000")<<" at prefix radius "<<(which==0?"1/20000":"1/2500")<<"; directed lower endpoint "<<floor.a<<"/"<<S<<"\n";
}
int main(){
    core(0);
    core(1);
}
