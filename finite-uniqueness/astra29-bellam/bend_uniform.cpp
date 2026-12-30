#include "flow.hpp"
#include "bend.hpp"
namespace {
struct Params{I r,A,K;};
I part(I a,int i,int n){return cap(a,a.l+(I(a.h)-a.l)*I(i,i+1)/n);}
Params locate(const Bound&bd,const Cover&cover,I rho){
 Params z{bd.r,bd.A,cover.out.K};
 for(int step=0;step<3;step++){
  int count=step?2:5,sub=step?5:8,hits=0;
  Params out{};
  for(int i=0;i<count;i++)for(int j=0;j<count;j++){
   I r=part(z.r,i,count),A=part(z.A,j,count);
   if(!trim(r,A,cover))continue;
   Flow g(bd,r,A,z.K,rho,160);g.alphas();g.defects();
   auto box=g.parameters();
   for(int a=0;a<sub;a++)for(int d=0;d<sub;d++){
    auto p=box;p[0]=part(r,a,sub);p[1]=part(A,d,sub);
    bool ok=true;for(int k=0;k<5&&ok;k++)ok=endbox::contract(p);
    if(!ok)continue;
    if(hits)out={hull(out.r,p[0]),hull(out.A,p[1]),hull(out.K,p[2])};
    else out={p[0],p[1],p[2]};
    hits++;
   }
  }
  need(hits>0,"empty population");
  z=out;
 }
 return z;
}
struct Status{
 long boxes=0,steps=0;
 I values{},left{},right{};
 bool hasL=false,hasR=false;
 void add(I gap,bend::Test&z,bool l,bool r){
  values=steps?hull(values,gap):gap;steps++;
  if(l){left=hasL?hull(left,z.bl):z.bl;hasL=true;}
  if(r){right=hasR?hull(right,z.br):z.br;hasR=true;}
 }
 bool ok()const{return steps&&hasL&&hasR&&values.l>-100&&(50*values).h<-1&&left.l>4&&(5*right).h<3;}
 void print(){
  printf("boxes=%ld triples=%ld ",boxes,steps);
  values.print("bend=");left.print("first=");right.print("last=");puts("");fflush(stdout);
 }
};
I center(I r,I A,I K,I x,I q){
 auto value=[](double r,double A,double K,double q,double x){
  I d=(1+I(r))*(expI(I(A)+x)-1)-A;
  return K*(I(q)-1)+(d+K*(1-I(r)))*expI(I(r)-q);
 };
 return I(value(r.l,A.l,K.l,q.l,x.l).l,value(min(r.h,q.h),A.h,K.h,q.h,x.h).h);
}
void run(Status&out,const Bound&bd,I r,I A,I K,I t,int div){
 Flow g(bd,r,A,K,t,div);g.alphas();g.defects();out.boxes++;
 I x=g.x1*t,ex=expI(A+x),d=(1+r)*(ex-1)-A;
 I ch=(1+r)*ex*(1+hc(r,g.Q)+g.xi1*t);
 need((K*r-d).l>0&&(d-K*r+ex-1).l>0,"center monotonicity");
 for(int i=0;i<g.count;i++){
  auto&o=g.s[i];I q=o.q,u=nonneg(g.alpha[i]*t);
  if((q+3*u).l>g.Q.h)continue;
  I Z=g.after(q,u),v=nonneg(u*I(1,inv(1-u/Z).h));if((Z+v).l>g.Q.h)continue;
  I E=g.after(Z,v),w=nonneg(v*I(1,inv(1-v/E).h));if((E+w).l>g.Q.h)continue;
  I end=g.after(E,w);
  auto l=g.measure(i,end,g.endcell(end.h));
  l.h=cap(l.h,hc(end,g.Q)+t*g.idx(g.Ef,end));
  l.m=cap(l.m,pospart(g.Q-end-end*l.h));
  I U=center(r,A,K,x,q)+g.Uf[i]*t,D=g.Df[i]*t;
  bend::Test z{q,u,v,w,K,U,D,o.D1,ch,I(1,5)/6/E,I(1,5)/6/Z,l};
  z.run();
  I gap=z.run();
  out.add(gap,z,q.meets(r),end.meets(g.Q));
 }
}
} // namespace
int main(int argc,char**argv){
 envcheck();constexpr int n=192;
 int div=argc>1?atoi(argv[1]):510,parts=argc>2?atoi(argv[2]):4;
 int rsub=argc>3?atoi(argv[3]):5,asub=argc>4?atoi(argv[4]):6;
 need(div>=100&&parts>0&&rsub>0&&asub>0,"parameters");
 Cover c(n,2048);auto z=c.out;need(witness(n,z.K.h).h<0,"trial");
 Bound b(n,z.r,z.A);b=profile(b,z.K,224,8,c);
 printf("grid=%d groups=%d slabs=%d*%d\n",div,parts,rsub,asub);
 bool ok=true;
 for(int i=0;i<parts;i++){
  I t=nonneg(I(i,i+1)/parts/n);
  auto v=locate(b,c,t);
  printf("i=%d ",i);t.print("rho=");v.r.print("r=");v.A.print("A=");v.K.print("K=");puts("");fflush(stdout);
  Status out;
  for(int a=0;a<rsub;a++)for(int j=0;j<asub;j++)
    run(out,b,part(v.r,a,rsub),part(v.A,j,asub),v.K,t,div);
  out.print();
  ok=ok&&out.ok();
 }
 printf("%s uniform gaps m>=%d\n",ok?"PASS":"FAIL",n);
 return !ok;
}
