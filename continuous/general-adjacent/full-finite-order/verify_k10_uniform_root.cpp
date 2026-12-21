// Count-free root residue lower bound at the ten-cost witness cap 4433/1000.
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
const I one(1),two(2),K=I::q(4433,1000);


#include <vector>
I P(I x,int n){I p(1);for(int j=0;j<n;++j)p=p*x;return p;}
const I cap=I::q(63,64), rlo=I::q(1,75),rhi=I::q(21,64), Tcap=I::q(8,25);
const I zero(0);
const I tgt=I::q(4,25);
I expL(I l) {I x(1),p(1);for(int i=1;i<=9;++i){p=p*l/I(i);x=x+p;}return x;}
I lossL(I l){
 // Lower 1-e^-L, the degree-four lower Taylor divided by L.
 return one-l/two+l*l/I(6)-l*l*l/I(24);
}
bool done(I L,I r,int& k){
 const I b=lo(L);
 if(( (one+r)*(expL(b)-one)-L-K*r ).a>0){k=0;return true;}
 const I e=r+L,Q=one+e,T=lossL(L);
 //
 // R_i ≥ D*(1-U)+(1+e)L T-L - L*B^2/(4(1+e)).
 // Numerically stable normalized root residue based on Taylor:
 // ((1+e) T-1)=r*T+ L*(1/2−L/3+L²/8−L³/24).
 I tau=I::q(1,2)-L/I(3)+L*L/I(8)-L*L*L/I(24);
 const I ab=pos(Q*L-e);
 const I lo0=r*T+L*tau-ab*ab/(I(4)*Q); // R_0/L, extends to L=0
 if((lo0-tgt*e).a<0)return false;
 //
 // Only use positive U-l correction through integral since h=aP and child q is analytically extended.
 I Z=pos(L-e/Q);
 const I U=L + Tcap*Q*Z*Z/(two*(r+Tcap*Q*(one-L)));
 I out=r*(one-U-tgt)+L*(lo0-tgt*e);
 if(out.a<0)return false;
 k=1;return true;
}
struct B{I a,r;int depth;};
int main(){
 long cuts=0,good=0,split=0;int dep=0;
 std::vector<B> st{{I(0,cap.b),I(rlo.a,rhi.b),0}};
 while(!st.empty()){
   auto z=st.back();st.pop_back();
   int type=0;
   if(done(z.a,z.r,type)){if(type)++good;else ++cuts;continue;}
   if(z.depth>=80||split>=400000){std::cerr<<double(z.a.a)/S<<","<<double(z.a.b)/S<<";"<<double(z.r.a)/S<<","<<double(z.r.b)/S<<"\n";throw std::runtime_error("unresolved");}
   bool first=(z.a.b-z.a.a)>=2*(z.r.b-z.r.a);
   B y=z;
   I& x=first?z.a:z.r;
   I& w=first?y.a:y.r;
   U m=x.a+(x.b-x.a)/2;
   if(m<=x.a||m>=x.b)throw std::runtime_error("resolution");
   x.b=m;w.a=m;dep=std::max(dep,z.depth);
   ++z.depth;++y.depth;
   st.push_back(z);st.push_back(y);++split;
 }
 if(cuts!=52||good!=158||split!=209||dep!=17)throw std::runtime_error("unexpected exact replay counts");
 if(cuts+good!=split+1)throw std::runtime_error("account");
 std::cout<<"PASS root residue lower "<<cuts<<","<<good<<","<<split<<","<<dep<<"\n";
}
