#include "kernel.hpp"
namespace ch {
using Box=std::array<I,6>;
long long nodes=0,leaves=0,cuts=0;
int maxd=0;
double limit=5.5,width=.1875,record=0;
long long budget=50000000;
bool check(Box X,int d=0){
 ++nodes;
 I q=X[0],a=X[1],g=X[2],b=X[3];
 if(!a.high(b.h)||!b.low(a.l))return true;
 I x=pospart(excess(a)+excess(b)+g*F(a,8).l);
 if(x.l>range(.074).h)return true;
 I Z=q+a,p=Z+g,R=p+b;
 I r=rfloor(R,x);
 if(!q.low(r.l)||r.l>41./128)return true;
 I rmax=min(q.h,41./128);
 I Q=Qceil(rmax,x);
 if(R.l>Q.h)return true;
 I C=pospart(Q-R);
 I qmax=Q-(a+b+g);
 if(!q.high(qmax.h))return true;
 if(!a.high((Q-q-g-b).h)||!g.high((Q-q-a-b).h)||!b.high((Q-q-a-g).h))return true;
 if(g.h<a.l&&!g.high(0))return true;
 Z=q+a;p=Z+g;R=p+b;
 if(!Z.high(Q.h)||!p.high(Q.h)||!R.high(Q.h))return true;
 C=pospart(Q-R);
 I k=delta(a,q);
 I l=pospart(g*(1+F(a,8).l));
 I h=expmin(g*(1+F(b,8)),g+range(.074)-excess(a)-excess(b));
 if(h.h<l.l)return true;
 I u=expI(I(-h.h,-l.l));if(!u.high(1))return true;
 I O=pospart(C+range(.074)-x.l);
 I w0=I(expI(-O.h).l);
 I w=X[5],kap=X[4];
 if(!w.low(w0.l)||!kap.high(delta(a*(1-a)*u,r).h))return true;
 I m=mass(q,r,a,Z,u).h;need(m.l>=0,"negative mass bound");
 I mi=1/(1+width/Z),mj=1/(1+width/R);
 auto source=geom(Z,k,u);
 double bound=0.;
 for(I W:{I(0),I(C.h)}){
    V x0=source.X.apply(p,b,w,W),y0=source.Y.apply(p,b,w,W);
    V e=m*prefix(kap,p,b,w,W);
    bound=max(bound,max(fnorm(x0,y0,mi,mj),fnorm(x0+e,y0+e,mi,mj)));
 }
 if(bound<limit*limit){
    ++leaves; maxd=max(d,maxd);record=max(record,bound);return true;
 }
 X[0]=q;X[1]=a;X[2]=g;X[3]=b;X[4]=kap;X[5]=w;
 if(d>=74||nodes>budget){
    std::printf("STOP nodes %lld depth %d norm2 %.12g\n",nodes,d,bound);
    for(auto j:X)j.print();
    std::puts("");
    u.print("u");m.print("m");kap.print("kap");w.print("w");
    r.print("rmin");Q.print("qmax");std::puts("");
    return false;
 }
 double e=Z.l+.01;
 double met[]={q.wid()/e,1.5*a.wid()/e,g.wid()/(p.l+.01),b.wid()/(R.l+.01),
    .6*kap.wid(),.9*w.wid()};
 int j=std::max_element(met,met+6)-met;
 double t=X[j].mid();need(t>X[j].l&&t<X[j].h,"cut");
 Box Y=X; X[j].h=t;Y[j].l=t;++cuts;
 return check(X,d+1)&&check(Y,d+1);
}
}
int main(){
 using namespace ch;
 envcheck();
 need(limit==5.5&&width==.1875,"exact constants");
 bool ok=check({I(range(.018).l,1.421875),I(0,.25),I(0,range(1.1).h),
               I(0,range(.31).h),I(0,1),I(0,1)});
 std::printf("%s limit %.12g weight %.12g nodes %lld cuts %lld leaves %lld depth %d squared %.17g\n",
  ok?"PASS":"FAIL",limit,width,nodes,cuts,leaves,maxd,record);
 return ok?0:1;
}
