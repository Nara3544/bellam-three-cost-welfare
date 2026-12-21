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
I pow(I x,int n){I p(1);for(int j=0;j<n;++j)p=p*x;return p;}
const I one(1),two(2),K=I::q(44814591370690667LL,10000000000000000LL);

#include <vector>

I powI(I a,int n){I x(1);for(int i=0;i<n;i++)x=x*a;return x;}
const I A_0=I::q(181,512),A_1=I::q(203,256),R_0=I::q(19,1000),R_1=I::q(117,512);
I width(I a){return point(widen(Int(a.b)-a.a));}
struct Small {
 long n=0, reject=0, keep=0, split=0;
 int depth=0;
};
using S3=std::array<I,3>;
bool S_reduce(const S3& z, int& how) {
    const I A=z[0],r=z[1],v=z[2];
    if((v-(I::q(7,8)*A*A)).a>0){how=1;return false;} // var cannot exceed A²−A²/8.
    const I mean_gap=one-A/I(8);
    // Strong convexity of -log(1-a) and the degree-two exponential lower sum.
    const I minq=(one+v/two+v*v/I(8))/powI(mean_gap,8);
    const I dmin=(one+r)*(minq-one)-A;
    if((dmin-K*r).a>0){how=2;return false;}
    const I hhi=hi(A);
    const I box_v=lo(v);
    const I glo=hi(A)+(I::q(7,8)*hhi*hhi-box_v)/I(4);
    I M[5];
    for(int j=0;j<5;j++){
      I p=hi(A)*I::q(j,4);
      M[j]=p*p/(lo(r)+p);
    }
    const I Ghi=minimum(hi(glo),hi(hi(A)+I::q(3,7)*hi(A)*(M[0]+two*M[1]+two*M[2]+two*M[3]+M[4])/I(8)));
    I H(0);
    for(int j=0;j<4;j++){
      I p=lo(A)*I::q(2*j+1,8);
      H=H+lo(A)/(hi(r)+p)/I(4);
    }
    I ss=lo(A)*lo(A)/I(8)+lo(v);
    H=H+ss/(two*powI(hi(r)+hi(A),2))+pos(Ghi-hi(A))/(hi(r)+hi(A));
    if(((one+r)*minq+pos(dmin)*H-K*Ghi).a>0){how=3;return false;}
    return true;
}
void prove(S3 b,int mode){
   std::vector<std::pair<S3,int>> st={{b,0}};
   Small P;long rejected[5]={};
   I rlo=I::q(1,50),rhi=I::q(113,500),
       Alo=I::q(9,25),Ahi=I::q(79,100),
       vhi=I::q(13,200);
   while(!st.empty()){
     auto [c,d]=st.back();st.pop_back();P.n++;
     int why=0;
     if(!S_reduce(c,why)){rejected[why]++;P.reject++;continue;}
     I A=c[0],r=c[1],v=c[2];
     bool yes=true;
     if(mode==0)yes=v.b<=vhi.a;
     if(mode==1)yes=A.a>=Alo.b&&A.b<=Ahi.a;
     if(mode==2)yes=r.a>=rlo.b&&r.b<=rhi.a;
     if(mode==3)yes=(v-I::q(1,4)*A*A).b<=0;
     if(yes){P.keep++;continue;}
     P.depth=std::max(P.depth,d);
     if(d>=45||P.split>=2000000){
        std::cout<<"UNRESOLVED mode "<<mode<<" depth "<<d<<" splits "<<P.split<<"\n";
        for(auto t:c)std::cout<<double(t.a)/S<<".."<<double(t.b)/S<<" ";std::cout<<"\n";
        throw std::runtime_error("incomplete cover");
     }
     int j=0;
     for(int i=1;i<3;i++)if(width(c[i]).a*(i==2?3:1)>width(c[j]).a*(j==2?3:1))j=i;
     U l=c[j].a,u=c[j].b,m=widen((Int(l)+u)/2);
     if(!(l<m&&m<u))throw std::runtime_error("mesh");
     auto y=c;
     c[j]=I(l,m);y[j]=I(m,u);
     st.push_back({y,d+1});st.push_back({c,d+1});
     P.split++;
   }
   if(P.keep+P.reject!=P.split+1)throw std::runtime_error("accounting");
   const long expected[4][4]={{4740,276,5015,25},{860,166,1025,29},{1936,833,2768,28},{2452,270,2721,20}};
   if(P.reject!=expected[mode][0]||P.keep!=expected[mode][1]||P.split!=expected[mode][2]||P.depth!=expected[mode][3])throw std::runtime_error("replay counts");
   std::cout<<"PASS "<<mode<<" "<<P.n<<" reject "<<P.reject<<" by "<<rejected[1]<<","<<rejected[2]<<","<<rejected[3]<<" keep "<<P.keep<<" split "<<P.split<<" depth "<<P.depth<<"\n";
}
int main(){
   S3 initial={I(A_0.a,A_1.b),I(R_0.a,R_1.b),I(0,(I::q(7,8)*hi(A_1)*hi(A_1)).b)};
   for(int j=0;j<4;j++)prove(initial,j);
}
