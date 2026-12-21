// Exact nine-cost joint first/top strong convexity in the tilted chart.
// GCC 12+ or Clang with __int128 supported.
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
I inv(I x){if(x.a<=0)throw std::domain_error("nonpositive reciprocal");return I(dn(Int(S)*S,x.b),up(Int(S)*S,x.a));}
I operator/(I x,I y){return x*inv(y);}
I minimum(I x,I y){return I(std::min(x.a,y.a),std::min(x.b,y.b));}
I maximum(I x,I y){return I(std::max(x.a,y.a),std::max(x.b,y.b));}
I point(U x){return I(x,x);}
I lo(I x){return point(x.a);}
I hi(I x){return point(x.b);}
I pos(I x){return maximum(x,I(0));}
I pow(I x,int n){I p(1);for(int j=0;j<n;++j)p=p*x;return p;}
const I mu=I::q(2,1);
const I zero(0),one(1),two(2),K=I::q(44814591370690667LL,10000000000000000LL);
I prob_lo(I A,int m){return lo(inv(pow(one-lo(A)/I(m),m)));}
I Hroot_lo(I a,I R,int m){
 const I A=lo(a),r=hi(R);
 I z;const int n=8;
 for(int i=0;i<n;++i)z=z+inv(r+A*I::q(2*i+1,2*n));
 return lo(A*z/I(n)+ A*A/(I(2*m)*pow(r+hi(a),2)));
}

using B=std::array<I,4>; // r,u,b,p
struct Stats {U mask=0,act=0,pos=0,split=0;int depth=0;};
void go(B Bx, int D, Stats& st) {
  if(D>st.depth)st.depth=D;
  I r=Bx[0], u=Bx[1], b=Bx[2], p=Bx[3];
  I L=p+b,A=L+u,R=r+u;
  if((b-u).b<0||(p-I(6)*u).b<0||(I(6)*b-p).b<0||(A-I(50)*u).a>0||
     A.a>I::q(79,100).b||A.b<I::q(9,25).a||(r-I::q(3,20)*A*A).b<0){++st.mask;return;}
  try { const I Qlo=prob_lo(p,6),k=K,den=(one-u)*(one-b);
  const I C=(one+r)*Qlo/den;
  const I dmin=pos(C-one-r-A);
  if((dmin-k*r).a>0){++st.act;return;}
  const I hlo=maximum(Hroot_lo(L,R,7),Hroot_lo(p,R,6)+b/(R+p));
  const I Hlo=hlo+u/r;

  if(dmin.a<=0)goto split;
  {
    // Bound the unknown six-hazard product Q by activation and AM-GM.
    const I Dh=k*r;
    const I Qhi=(one+r+A+Dh)*den/(one+r);
    if((Qhi-Qlo).b<0){++st.act;return;}

    const I ehi=pos(L-R*hlo);
    const I Bp=R+p, XL=R-u*L;
    if(XL.a<=0)goto split;
    const I EC=R/(pow(one-u,2)*(one-b));
    const I Cu=EC*Qlo,Cuhi=EC*Qhi,Cubhi=Cuhi/(one-b);
    const I db=C/(one-b)-one,dubh=(one+r+A+Dh)/(one-b)-one;
    const I e1=pos(p/Bp);
    const I Vlo=inv(Bp),Vhi=inv(R)+u*e1/XL;
    const I Hulo=R/pow(r,2),Huhi=Hulo+ehi*R/pow(XL,2);
    const I Fuu=two*Cu/(one-u)*(one+Hlo)+two*Cu*Hulo+two*dmin*R/pow(r,3)-mu;
    const I Fbb=two*C/pow(one-b,2)*(one+Hlo)+two*db*Vlo-mu;
    const I Fub0=Cuhi*Vhi+dubh*Huhi+pos(Dh*R/pow(XL,2)-K)*e1;
    const I x=one+Hlo;
    const I fuu0=two*Cu*Hulo+two*dmin*R/pow(r,3)-mu;
    const I fbb0=two*db*Vlo-mu;
    const I au=two*Cu/(one-u),ab=two*C/pow(one-b,2),ac=Cubhi;
    // Lower bound on C_uu*C_bb - C_ub^2 with the common Q factored.
    // The conservative expression subtracts 2*C_u inside the bracket
    // instead of the exact 1*C_u. This deliberately sacrifices positive slack.
    const I a2=lo(two*Cu/pow(one-b,2)*(two*C/(one-u)-Cu));
    const I a1sharp=two*x*a2+au*fbb0+ab*fuu0-two*ac*Fub0;
    const I a0=a2*x*x+(au*fbb0+ab*fuu0-two*ac*Fub0)*x+fuu0*fbb0-Fub0*Fub0;
    if(fuu0.a>0&&fbb0.a>0&&Fuu.a>0&&Fbb.a>0&&a0.a>0&&a1sharp.a>=0&&a2.a>=0&&(Fuu*Fbb-pow(K*e1,2)).a>0){++st.pos;return;}
    auto packed=[&](I q){
       const I cc=(one+r)*q/den,dd=pos(cc-one-r-A),dbc=cc/(one-b)-one;
       const I Cx=EC*q,Cxy=Cx/(one-b);
       const I uc=two*Cx/(one-u),bc=two*cc/pow(one-b,2);
       const I ua=two*Cx*Hulo+two*dd*R/pow(r,3)-mu,ba=two*dbc*Vlo-mu;
       const I ca=Cx*Vhi+dbc*Huhi+pos(Dh*R/pow(XL,2)-K)*e1;
       const I v2=two*Cx/pow(one-b,2)*(two*cc/(one-u)-Cx); // same conservative lower expression
       const I v1=uc*ba+bc*ua-two*Cxy*ca;
       const I v0=ua*ba-ca*ca;
       return ua.a>0&&ba.a>0&&(v2*x*x+v1*x+v0).a>0&&(two*v2*x+v1).a>=0&&v2.a>=0&&
       (((uc*x+ua)*(bc*x+ba))-pow(K*e1,2)).a>0;
    };
    bool ok=true;
    for(int k1=0;k1<8;++k1) {
      const U a=Qlo.a+dn(Int(Qhi.b-Qlo.a)*k1,8),b=Qlo.a+up(Int(Qhi.b-Qlo.a)*(k1+1),8);
      if(!packed(I(a,b))){ok=false;break;}
    }
    if(ok){++st.pos;return;}
  }
  } catch(const std::overflow_error&) { } catch(const std::domain_error&) { }
split:
  if(D>=70||st.split>=10000000){
   std::cout<<"UNRESOLVED depth "<<D<<" splits "<<st.split<<std::endl;
   for(auto x:Bx)std::cout<<double(x.a)/S<<" "<<double(x.b)/S<<std::endl;
   throw std::runtime_error("open");
  }
  const std::array<U,4> weight{3,6,2,1};
  int i=0;for(int j=1;j<4;j++)if((Bx[j].b-Bx[j].a)*weight[j]>(Bx[i].b-Bx[i].a)*weight[i])i=j;
  U l=Bx[i].a,h=Bx[i].b,m=l+(h-l)/2;if(!(l<m&&m<h))throw std::runtime_error("mesh");
  ++st.split;if(st.split%100000==0)std::cout<<"running "<<st.mask<<" "<<st.act<<" "<<st.pos<<" "<<st.split<<std::endl;
  Bx[i]=I(m,h);go(Bx,D+1,st);Bx[i]=I(l,m);go(Bx,D+1,st);
}
int main(){
  B box{I(I::q(1,50).a,I::q(113,500).b),I(I::q(9,1250).a,I::q(79,800).b),
    I(I::q(9,200).a,I::q(3,10).b),I(0,I::q(79,100).b)};
  Stats s;go(box,0,s);
  if(s.mask+s.act+s.pos!=s.split+1)throw std::runtime_error("accounting");
  if(s.mask!=13018||s.act!=4358||s.pos!=92483||s.split!=109858||s.depth!=24)throw std::runtime_error("unexpected deterministic counts");
  std::cout<<"PASS "<<s.mask<<" "<<s.act<<" "<<s.pos<<" "<<s.split<<" depth "<<s.depth<<std::endl;
}
