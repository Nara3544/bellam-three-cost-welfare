// Enclose the change of the sign test across two consecutive triples.
// The epsilon-scaled low-order polynomial is differentiated along the
// segment joining their states. Only a size bound is used on its remainder.
#include "criterion.hpp"

using namespace mesh;
using namespace cert;
namespace {
struct Jv {
  I v,d;
  Jv(I a=I(0),I b=I(0)):v(a),d(b){}
  Jv(double x):v(x){}
};
Jv operator-(Jv a){return {-a.v,-a.d};}
Jv operator+(Jv a,Jv b){return {a.v+b.v,a.d+b.d};}
Jv operator-(Jv a,Jv b){return {a.v-b.v,a.d-b.d};}
Jv operator*(Jv a,Jv b){return {a.v*b.v,a.d*b.v+a.v*b.d};}
Jv operator/(Jv a,Jv b){I v=a.v/b.v;return {v,(a.d-b.d*v)/b.v};}
Jv sq(Jv a){return {sq(a.v),2*a.v*a.d};}
struct Shape:Test {
 I L,W,del,ds,Kleft,D0,Add,den;
 I ep0,pdx,capx;
 long cnt=0;
 int dep=0; long leaves=0; I spread[3]={I(1,-1),I(1,-1),I(1,-1)};
 double margin[3]={1e10,1e10,1e10};long passed[3]{};
 // Upper bound for |P'|/x on either input prefix.
 I boundp(I Qend){
   I E=e.A/(4000*e.r),u=pos(Qend-e.r);
   I source=2*sq(1+E)*u*(e.d/(e.r*Qend)+e.k*.5);
   I P=source/(1-E*e.B);
   return (3*E*source+3*E*(1+E)*e.B*P)/(1-e.am*E*e.B);
 }
 // Bound for the error of C_j divided by epsilon.
 I tail(int j){
   I rem=0;
   for(int k=0;k<3;k++)rem+=f[k]*tails[j][k];
   I extra=rem*ep[order-3];
   I c=inv(1-eps);
   I u=c*eps;
   I w=3*c*sq(1+u);
   I dw=3*sq(1+u)*(1+2*q*u+u*(2+2*q*u));
   I zmax=3*c;
   I drop=(1+eps)*power(q,4)*pdx*(dw*power(zmax,3)/6+w*sq(zmax));
   return (extra+drop)*h;
 }
 template<int start, size_t size>
 Jv eval_jet(const Term (&terms)[size],const Jv& l,const Jv& w,
             const Jv& step,const Jv& abscissa,const Jv (&power_m)[N],const Jv (&factor)[3]){
     Jv v[4][N];
     for(int j=0;j<4;j++){
       Jv root=(j==0?l:j==1?w:j==2?step:abscissa);
       v[j][0]=Jv(1);
       for(int i=1;i<N;i++)v[j][i]=v[j][i-1]*root;
     }
     Jv s;
     for(auto t:terms){
        require(t.degree>=start && t.degree<=order && t.q>=0 && t.q<N &&
                t.t>=-1 && t.t<N && t.left>=0 && t.left<N && t.right>=0 &&
                t.right<N && t.factor>=0 && t.factor<3,"bad term");
        Jv term=Jv(t.value)*factor[t.factor]*v[3][t.q];
        if(t.t>=0)term=term*power_m[t.t];
        s=s+term*v[0][t.left]*v[1][t.right]*v[2][t.degree-start];
     }
     return s;
 }
 // Change of V divided by the first step x.
 I principal(bool mass,I coeff,I off){
   I x=capx;
   I ratio=(1+eps*L)/sq(1-eps*W);
   I c=cut(x*ratio,e.am);require(!c.empty(),"fourth step");
   I fin=R-(q+x*.5)*x*e.P;
   Jv r0(R,-R-(1-x)*(q+x*.5)*e.P+e.k*(q+x));
   Jv pr(e.P, -(2-x)*e.P+sq(1-x)*e.P1+2*x*fin/sq(q+x));
   // h includes the root. M and higher moments do not.
   I valM=M/(z+c*I(0,1));
   Jv H(h-1,-ratio*(inv(z)+valM));
   Jv m(M,-ratio*(h-1-z*valM));
   Jv v(V,-ratio*(c*(h-1)+2*(1-c)*M-(2-c)*V+sq(c)*I(0,1)*M/z));
   Jv Q(q,1),l(L,((1+eps*L)*ds+W)/q);
   Jv p=sq(Q)*pr*.5,k=sq(Q)*e.k;
   Jv s2=H-2*m+v,n=m-v;
   Jv a=(r0+p)*(m-2*v-1)+Q*r0*s2-k*n;
   Jv d=-Q*r0*(n+Q*s2)+Q*p*(3*s2-n-2*(1+v))+k*(1+m-Q*(2*s2-n));
   Jv pred=mass?3-4*l-3*Q-sq(Q)/l:3-4*l;
   Jv w0=pred*a+d;
   Jv moments[N]={H,m,v};
   for(int j=3;j<N;j++){
      I bound=j*(mom[j-1]-mom[j])+I(0,1)*j*(j-1)/2*c*power(T+c,j-2)*(h-1);
      bound+=power(c,j)*I(0,1)*M/z;
      moments[j]=Jv(mom[j],-ratio*bound);
   }
   Jv m3=moments[3];
   Jv factors[3]={r0,p,k};
   I ed=((1+eps*L)*W-1+eps*W)*eps/(q*(1-eps*W)*(1+eps/(1+eps*L)));
   I difd=ed*ds+(1+eps*L)/q*(ds-ds);
   Jv eg(eps,ed),dl(del,difd),wc(W,l.d+difd);
   Jv d1=(r0+p)*(-3+5*m-14*v+6*m3)+r0*(Q*(2*(H-m)-3*(1+v))+3*sq(Q)*(H-m))+k*(1+v);
   Jv cf=eval_jet<3>(terms1,l,wc,eg,Q,moments,factors);
   Jv f1=eval_jet<4>(diff0,l,0,eg,Q,moments,factors);
   Jv add=d1-eval_jet<4>(diff1,l,dl,eg,Q,moments,factors)*eg;
   Jv t=mass?2*l+Q:2*l;
   Jv d0=mass?(l+Q)*(2*l+Q):2*sq(l);
   Jv expr=f1+(add+(a*t-cf)/l)*d0/(1+eg*t);
   I worst=tail(1)+tail(2)+eps*tail(1)*off/(L*coeff);
   I rem=2*(1+eps*L)*worst/q;
   I residual=(eg*expr).d;
   return w0.d+residual+pm(rem.h);
 }
 bool sign(int imass,I right){
   I mult=imass?2*L+q:2*L;
   I off=imass?(L+q)*(2*L+q):2*sq(L);
   I coeff=1+eps*mult;
   I d0=ds*coeff+off;
   I mid=L.mid();
   I key=imass?1-q:I(1);
   I p2=4*sq(mid)-3*key*mid+(4*(L+mid)-3*key)*(L-mid)+(imass?sq(q):I(0));
   I v2=B*p2+D0+right+eps*(-(3-2*L)*Kleft+(Add-B*mult)*off/coeff);
   I gap=cut(d0*den/coeff,v2);
   if(gap.empty()||!gap.zero())return true;
   I result=principal(imass,coeff,off);
   bool ok=imass&&ep0.l>=.16 ? result.l>0:result.h<0;
   if(ok){
      int i=(imass&&ep0.l>=.16)?2:imass;
      ++passed[i];
      spread[i]=hull(spread[i],ep0);
      margin[i]=min(margin[i],i==2?result.l:-result.h);
   }
   return ok;
 }
 bool checkit(I r,I Q,I p,I baseep){
    ++cnt;
    e.init(r,Q,I(4.0378,4.03878),I(0,.000128),.000538);
    I xi=e.A/(4000*r);
    baseep.h=min({baseep.h,(xi*(1+xi)).h,(e.am/p).h});
    if(baseep.empty())return true;
    I epsbox(pos(baseep/(1+baseep)).l,baseep.h);
    capx=cut(e.am,baseep*p/I(1,(1+baseep).h));
    if(capx.empty())return true;
    I qbox=I(p.l,min(Q.h,(p+capx).h));
    ep0=p;
    pdx=boundp(qbox);
    e.P1=cut(e.P1,pm((pdx*capx).h));
    if(!prepare(qbox,3,epsbox))return true;
    if(B.l<=0)return false;
    auto g=calc<1>(terms1),d=calc<2>(terms2);
    L={.125,.931};W={0,.931};
    for(int i=0;i<8;i++){
       I lc=g.eval(L,W),rc=d.eval(L,W);
       if(!narrow(L,-(A+eps*lc)/B)||!narrow(W,-(A+eps*rc)/B))return true;
       I ll=L.mid(),wr=W.mid();
       if(!narrow(L,ll-(zero(ll)+eps*lc)/B)||!narrow(W,wr-(zero(wr)+eps*rc)/B))return true;
       I dif=eps*(lc-rc)/B;
       if(!narrow(W,L+dif)||!narrow(L,W-dif))return true;
    }
    I eqleft=g.eval(L,W),eqright=d.eval(L,W);
    Kleft=eqleft;
    del=cut(W-L,eps*(eqleft-eqright)/B);
    if(del.empty())return true;
    auto [D,tilde,add]=difference(L,del);
    D0=D;Add=add;
    den=B+eps*add;
    if(den.l<=0)return false;
    ds=cut((eqleft-eqright)/B,((3-2*L)*A+D+tilde)/den);
    if(ds.empty())return true;
    bool ha=sign(0,tilde);
    bool ma=sign(1,tilde);
    return ha&&ma;
 }
 bool search(I r,I Q,I p,I f,int depth=0){
    dep=max(dep,depth);
    I band(.06775,.06801);
    if(!narrow(r,band+.25*(Q-.64))||!narrow(Q,.64+4*(r-band)))return true;
    if(!narrow(p,I(r.l,Q.h)))return true;
    if(checkit(r,Q,p,f)){++leaves;return true;}
    if(depth>=38||cnt>1500000){
       puts("FAIL");for(auto x:{r,Q,p,f})show(x);puts("");return false;
    }
    double u=max({r.width(),Q.width()*.6,p.width()*1.5,f.width()*.23});
    I l0,l1;
    auto halve=[&](I x){l0=I(x.l,x.mid());l1=I(x.mid(),x.h);};
    if(u==r.width()){
      halve(r);return search(l0,Q,p,f,depth+1)&&search(l1,Q,p,f,depth+1);
    }
    if(u==Q.width()*.6){
      halve(Q);return search(r,l0,p,f,depth+1)&&search(r,l1,p,f,depth+1);
    }
    if(u==p.width()*1.5){
      halve(p);return search(r,Q,l0,f,depth+1)&&search(r,Q,l1,f,depth+1);
    }
    halve(f);return search(r,Q,p,l0,depth+1)&&search(r,Q,p,l1,depth+1);
 }
};
}
int main(){
 Shape s;
 for(auto q:{I(.06743,.16),I(.16,.64144)}){
   if(!s.search({.06743,.06836},{.63871,.64144},q,{0,.0023}))return 1;
 }
 printf("%ld boxes %ld leaves max depth %d\n",s.cnt,s.leaves,s.dep);
 for(int j=0;j<3;j++){
   require(s.passed[j] && s.margin[j]>0,"slope tests");
   printf("slope %d %ld minimum %.9g location ",j,s.passed[j],s.margin[j]);
   show(s.spread[j]);puts("");
 }
 puts("PASS adjacent changes in second differences");
}
