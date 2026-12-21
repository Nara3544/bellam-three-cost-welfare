// Exact (sum, scale, variance) restrictions for a candidate nine-cost diagonal.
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
const I one(1),two(2),K=I::q(44814591370690667LL,10000000000000000LL);



#include <vector>
I pow(I x,int n){I p(1);for(int j=0;j<n;++j)p=p*x;return p;}
I absI(I x){return I(std::max(-x.b,x.a),std::max(-x.a,x.b));}
const I cap=I::q(79,100), rlo=I::q(1,50),rhi=I::q(113,500), amax=I::q(3,10), smax=I::q(51,100);
const I zero(0);
I expL(I l) {I x(1),p(1);for(int i=1;i<=7;++i){p=p*l/I(i);x=x+p;}return x;}
using B=std::array<I,5>;  // (r,p,a,t,s), total L=p+a+t.
bool done(const B& data,int& k){
 const I r=data[0],p=data[1],a=data[2],t=data[3],s=data[4],L=p+a+t,e=r+L,Q=e+s;
 if((L+s).a>cap.b){k=0;return true;}
 const I QQ=lo(expL(lo(p)+lo(t))/((one-lo(a))*(one-lo(s))));
 const I d=(one+r)*(QQ-one)-(hi(L)+hi(s));
 if((d-K*r).a>0){k=0;return true;}
 const I Pmax=inv(one+t); // h/a <= 1/(1+t)
 const I h0=a*Pmax,V=r+p+h0*(one-s),W=r+p+h0*(one+e);
 //

 const I hLo=a*pos(one-t), ZZ=r+p;
 const I Wlo=ZZ+hLo*(one+e);
 const I decomp=Q*Pmax/V, lambda=h0*Q/V;
 const I ND=L*pow(a,3)*pow(decomp,4)*(ZZ+a)/Wlo;
 if(lambda.b>=I::q(3,4).a)return false;
 // Between D=0 and D=r the ratio (D+(r+p)p)/(D+eL) increases.
 const I adj=(r+(r+p)*p)/(r+e*L);
 if((ND*adj).b>=I::q(8,67).a)return false;
 // Absolute transfer for non-root poles, raw slope in (-3/7,1).
 // For ell≥0 take upper coefficient (1−a)/(1−h0(1+e)) OR 1.
 const I posCase=maximum(one,(one-a)/(one-h0*(one+e)));
 // For negative pole magnitude ≤3/7 take 1 OR upper coefficient at that endpoint.
 const I negCase=maximum(one,(one+I::q(3,7)*a)/(one+I::q(3,7)*hLo*(one+e)));
 const I coeff=maximum(posCase,negCase);
 const I transfer=L*pow(a,3)*pow(decomp,4)*coeff;
 if((transfer*adj).b>=I::q(1,5).a)return false;

 k=1;return true;
}
struct State{B b;int depth;};
int main(){
 long cuts=0,good=0,split=0;int dep=0;
 B start{I(rlo.a,rhi.b),I(0,cap.b),I(0,amax.b),I(0,cap.b),I(0,smax.b)};
 std::vector<State> st{{start,0}};
 while(!st.empty()){
   auto z=st.back();st.pop_back();int k=0;
   try{if(done(z.b,k)){if(k)++good;else ++cuts;continue;}}catch(const std::overflow_error&){}catch(const std::domain_error&){}
   if(z.depth>=90||split>=20000000){
     for(auto x:z.b)std::cerr<<double(x.a)/S<<","<<double(x.b)/S<<" ";std::cerr<<"\n";
     throw std::runtime_error("unresolved");
   }
   const int wts[]={4,1,2,1,1};int axis=0;
   for(int i=1;i<5;++i)if((z.b[i].b-z.b[i].a)*wts[i]>(z.b[axis].b-z.b[axis].a)*wts[axis])axis=i;
   const U l=z.b[axis].a,h=z.b[axis].b,m=l+(h-l)/2;
   if(m==l||m==h)throw std::runtime_error("resolution");
   auto y=z;y.b[axis]=I(l,m);z.b[axis]=I(m,h);
   dep=std::max(dep,z.depth);++z.depth;++y.depth;
   st.push_back(z);st.push_back(y);++split;
   if(split%100000==0)std::cerr<<"progress "<<cuts<<","<<good<<","<<split<<","<<dep<<"\n";
 }
 if(cuts+good!=split+1)throw std::runtime_error("account");
 if(cuts!=191230||good!=309377||split!=500606||dep!=38)throw std::runtime_error("deterministic counts");
 std::cout<<"PASS transfer "<<cuts<<","<<good<<","<<split<<","<<dep<<"\n";
}
