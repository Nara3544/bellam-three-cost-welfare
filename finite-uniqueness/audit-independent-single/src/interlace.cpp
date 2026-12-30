// Entire finite part of the comparison between consecutive support sizes.
#define VALUES_LIBRARY
#include "values.cpp"
struct Shape {
 Vec q,price,F,a,gap,mass;
 Shape(int n,Outer&out):q(n+1),price(n+1),F(n+1),a(n+1),gap(n+1),mass(n+1){
  Guess z;Value u(n,out,&z);
  need(u.loc<1.e-9,"stationary certificate radius");
  I rad=u.loc;
  I p=1,w=z[0],x=inv(1+w);
  Vec pref(n+1);
  for(int i=0;i<=n;i++){
   if(i){
    a[i]=I(z[i])+ball(u.loc);p=p*(1-z[i]*I(1));w=w+I(z[i]);
    need(a[i].l>0&&(3*a[i]).h<1,"width test");
   }
   pref[i]=p;
   q[i]=w+ball((rad*root(I(i+1))).h);
   price[i]=1-x*p+ball((rad*root(1+2.25*I(i))).h);
  }
  for(int i=0;i<=n;i++){
   F[i]=i==n?I(1):p/pref[i]+ball((rad*1.5*root(I(n-i))).h);
   if(i){gap[i]=a[i]*(1-price[i-1]);mass[i]=F[i]*a[i];}
  }
 }
};
int main(int argc,char**argv){
 envcheck();
 int start=argc>1?atoi(argv[1]):7,last=argc>2?atoi(argv[2]):2499;
 need(7<=start&&start<=last&&last<=4000,"comparison range");
 Outer out;Shape old(start,out);
 double lower[11];long long cases[11]{};
 for(double&x:lower)x=1000;
 for(int m=start;m<=last;m++){
  Shape next(m+1,out);
  auto use=[&](int j,I diff){
   I u=diff*m*(m+1);
   need((100*u).l>1,"strict interlace or contraction");
   lower[j]=min(lower[j],u.l);++cases[j];
  };
  for(int i=0;i<=m;i++){
   use(0,old.q[i]-next.q[i]);
   use(1,next.q[i+1]-old.q[i]);
   use(2,old.price[i]-next.price[i]);
   use(3,next.price[i+1]-old.price[i]);
   use(4,old.F[i]-next.F[i]);
   if(i<m)use(5,next.F[i+1]-old.F[i]);
   if(i){
    use(6,old.a[i]-next.a[i]);
    use(7,old.mass[i]-next.mass[i]);
    use(8,old.gap[i]-next.gap[i]);
   }
  }
  use(9,old.a[m]-next.a[m+1]);
  use(10,old.gap[m]-next.gap[m+1]);
  old=std::move(next);
  if(m%100==0||m==last){printf("PASS m=%d\n",m);std::fflush(stdout);}
 }
 const char*names[]={"q_left","q_right","price_left","price_right","F_left","F_right","a","mass","gap","a_top","gap_top"};
 for(int j=0;j<11;j++)printf("PASS %s cases=%lld scaled=%.14g\n",names[j],cases[j],lower[j]);
 printf("PASS strict interlacing and decrease m=%d..%d\n",start,last);
}
