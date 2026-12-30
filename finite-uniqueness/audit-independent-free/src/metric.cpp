#include "scalars.hpp"
using namespace cert;
struct Rect{I x,Q,v;int n=0;};
struct Range{double l,h,r,beta,J,lower;};
int main(){
 for(auto p:{Range{.4,.89,.022,1.019,.97,-.155},Range{.45,.83,.029,1.026,1.13,-.025},Range{.50,.75,.042,1.03,1.13,.02},Range{.54,.71,.047,1.037,1.22,.075}}){
  I beta=p.beta,J=p.J;
  for(int mode=0;mode<2;++mode){
   std::vector<Rect> st={{{p.r,p.h},{p.l,p.h},{0.,.36}}};
   long n=0;int depth=0;
   while(!st.empty()){
    auto [x,Q,v,d]=st.back();st.pop_back();n++;
    if(x.l>Q.h)continue;
    x.h=min(x.h,Q.h);Q.l=max(x.l,Q.l);
    if(mode==1){
     v.h=min(v.h,up(x.h-p.r));if(v.h<v.l)continue;x.l=max(x.l,down(p.r+v.l));
    }
    I w0=inv(expi(x)),w=beta*w0,S=1+Q,H=tab.hc(x,Q);
    I g=S-x*H,ddg=((1+x)*S-x*(2+x)*H)/x;
    I hp=-g/x,hpp=(S-x*g)/sq(x),hppp=hpp-2*S/(x*sq(x));
    I L=(1-Q+S*x)/sq(x),Lp=(-2*(1-Q)-S*x)/(sq(x)*x),Lpp=(6*(1-Q)+2*S*x)/sq(sq(x));
    I b=x-1+w,bp=1-w;
    bool ok=false;
    if(mode==0){
      I f=J-S+(2-w)*H+b*L;
      I fp=w*H+(2-w)*hp+bp*L+b*Lp;
      I fpp=-w*H+2*w*hp+(2-w)*hpp+w*L+2*bp*Lp+b*Lpp;
      I t=L-H,t1=Lp-hp,t2=Lpp-hpp;
      ok=(f.l>0&&fp.h<0&&(2*f*fpp-sq(fp)).l>0&&t.l>0&&t1.h<0&&(2*t*(t2-2*t1+t)-sq(t1-t)).l>0);
    }else{
      // (exp(v)-1)/v, 10 terms + positive remainder
      I y=1;
      for(int j=10;j>=2;--j)y=1+v*y/j;
      y+=I(0.,0x1p-38);
      I db=1-w*y;
      I l=(L-H)*.5,lp=(Lp-hp)*.5;
      I r=x-v;r.l=max(p.r,r.l);
      I bq=cut(b-v*db,r-1+beta/expi(r));
      I score=J*(2-v)/sq(1-v)-.5*(ddg+bq*hppp)-bp*l-db*(2*l+v*lp);
      // derivative w.r.t. beta positive if 2l+v l'>0 and h'''<0
      ok=score.l>up(6*p.lower)&&hppp.h<0&&l.l>0&&(2*l+v*lp).l>0;
    }
    if(ok){depth=max(depth,d);continue;}
    if(d>48){
      printf("FAILED mode=%d n=%ld ",mode,n);show(x);show(Q);show(v);printf("\n");return 1;
    }
    int id=0;
    if(Q.width()*.25>x.width())id=1;
    if(mode&&v.width()*.7>max(Q.width()*.25,x.width()))id=2;
    Rect z{x,Q,v,d+1},u=z;
    if(id==0)z.x.h=u.x.l=x.mid();
    else if(id==1)z.Q.h=u.Q.l=Q.mid();
    else z.v.h=u.v.l=v.mid();
    st.push_back(z);st.push_back(u);
   }
   printf("PASS mode=%d range=%.3f..%.3f lower=%.4f nodes=%ld depth=%d\n",mode,p.l,p.h,p.lower,n,depth);fflush(stdout);
  }
 }
}
