// Uniform comparison of all CDF crossings, and the leading transport costs.
// The only data here are derived from F1--F5 by solving through order 1.
#include "../differences/formal.hpp"
using namespace dif;
namespace law {
Path primitive(const Path&f,I base){
 Path z=Path::make(f.j+1);I val=base;
 for(int i=0;i<cells;i++){
  int s=cells+1+i;
  (*z.d)[i][0]=val;
  for(int j=0;j<=f.j;j++){
    (*z.d)[i][j+1]=f.at(i,j)/(j+1);
    (*z.d)[s][j+1]=f.at(s,j)/(j+1);
  }
  I w=z.at(s,f.j+1);
  for(int k=f.j;k>0;k--)w=w*steps[i]+z.at(i,k);
  (*z.d)[s][0]=val+hull(0,steps[i])*f.at(s,0);
  val+=steps[i]*w;
 }
 (*z.d)[cells][0]=val;
 for(int j=0;j<=f.j;j++)(*z.d)[cells][j+1]=f.at(cells,j)/(j+1);
 z.tight();
 return z;
}
Path residual(I r){
 Path z=Path::make(depth);
 for(int i=0;i<count;i++){
   auto&row=(*z.d)[i];
   row[0]=exp(r-axis[i])/(1+r);
   for(int j=1;j<=depth;j++)row[j]=-row[j-1]/j;
 }
 return z;
}
I sub(const Path&f,int i,int j,int n){
 I x=steps[i]*hull(j,j+1)/n;
 int k=std::min(f.j,7);
 I z=f.at(cells+i+1,k);
 while(k>0){--k;z=z*x+f.at(i,k);}
 return z.cut(f.at(cells+i+1,0));
}
void proof(Formal&o){
 I r=o.r[0],Q=o.Q[0],M0=o.mass[0],C=o.C[0],s=r/(1+r);
 I c=o.mass[1]/M0,sigma=-o.C[1]/C;
 req((r-I::dec(".0678725052129")).l.sign()>0&&(I::dec(".0678725052131")-r).l.sign()>0&&
     (Q-I::dec(".6403607402130")).l.sign()>0&&(I::dec(".6403607402132")-Q).l.sign()>0,"continuum input for finite");
 req(c.high()<-.57&&c.low()>-.59&&sigma.low()>.18&&sigma.high()<.19,"atoms");
 Path q=coordinate(),w=residual(r),b=o.b[0],M=o.lam[0][0],N=o.lam[1][0];
 Path L=primitive(b/2,-s*o.r[1]);
 req((L.right()+o.Q[1]+sigma).contains0(),"location identity");
 req(b.deriv(1).range().l.sign()>0&&b.range().low()>.29&&b.range().high()<.72,"increasing b");
 req(L.range().low()>-.01&&L.range().high()<.17,"position");
 Path B=(1+Q)*inv(q)-M,A=N-c*M+B*L,U=b*inv(q)-A;
 // Use small subintervals for signs only. Intervals for integrals use all jets.
 I up,down;int n=12;
 for(int i=0;i<cells;i++)for(int j=0;j<n;j++){
  I h=hull(0,I(1)/2500),y=sub(q,i,j,n),beta=sub(b,i,j,n),V=sub(M,i,j,n);
  I a=sub(N,i,j,n)+hull(-3,3)*h;
  I z=c+hull(-1,1)*h/8;
  I d=sub(L,i,j,n)+hull(-2,2)*h;
  I small=d-(beta+h/2)*(1-exp(y-Q))/(1-I::dec(".00032"));
  auto term=[&](I t){
    // Use the mean value formula on the two analytic extensions.
    I u=y+h*t;
    I bb=(1+Q)/y-V;
    I B0=(1+Q)/hull(y,u)-(V+hull(-26,26)*h*absI(t));
    req(hull(y,u).low()>.067&&hull(y,u).high()<.65&&
        B0.l.sign()>0&&bb.l.sign()>0,"mean value range");
    return a-z*V+(1+h*z)*t*B0;
  };
  I first=(beta-h/2)/(y+h*h)-term(d);
  I second=term(small);
  if(i==0&&j==0){up=first;down=second;}else{up=hull(up,first);down=hull(down,second);}
 }
 up.print("cell-up ");down.print("  cell-down ");puts("");
 req(up.low()>.5&&down.low()>.04,"uniform margins");
 // l^1 costs and mass shifts. w=1-d, L the change in -log w at fixed q.
 I alpha=-c/M0,beta=exp(r-Q)*(o.r[1]/(1+r)+sigma);
 // The cost atom is P_m=(1+r_m)/C_m, so the moving left endpoint contributes r_1.
 req((beta+exp(r-Q)*o.ell[1]).contains0(),"cost mass by logarithmic product");
 Path G=sigma*sigma*inv(b)-sigma+b/2;
 Path J=U*U*inv(b*B)+A-b*o.lam[0][2]*inv(q)+(b*B)/2;
 // Compare the full CDF integral with positive part plus exact mean change.
 I Wseller=2*s*beta+(sigma*sigma-o.Q[1]-(1+Q)*sigma)/C;
 I Wbuyer=(w*U*U*inv(b*B)).integral()/M0+
             (o.Q[1]-(1+Q)*(o.r[1]/(1+r)+c))/((1+r)*M0);
 Wseller.cut(s*beta+G.integral()/C);
 Wbuyer.cut(alpha/C+(w*J).integral()/M0);
 puts("PASS mean changes agree with integrated signed CDFs");
 auto emit=[](const char*n,I v){
   req(v.l.sign()>0&&v.rad2()<1e-22,"tight positive enclosure");
   v.print(n,26);puts("");
 };
 emit("cost gap ",s);emit("value gap ",inv(C));
 emit("mass cost0 ",beta);emit("mass value1 ",alpha);
 emit("W1 seller ",Wseller);emit("W1 buyer ",Wbuyer);
}
}
int main(int argc,char**argv){
 init();auto z=estimate();
 geometry(z[0],z[1],argc>1?std::atoi(argv[1]):96,argc>2?std::atoi(argv[2]):40);
 Formal o(2,1,argc>3?std::atoi(argv[3]):4,z);
 for(int n=0;n<=1;n++){o.state(n);o.mesh(n);finish();}
 law::proof(o);finish();puts("PASS uniform laws m>=2500 and both W1 limits");
}
