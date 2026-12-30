// Ratios at consecutive optimal staircases using the coordinate certificate.
#define VALUES_LIBRARY
#include "values.cpp"
I rate(Outer&out,int n){
 Guess z; Value data(n,out,&z);
 I err=ball(data.loc);
 I u=z[1]+err,r=z[0]+err,p=1;
 for(int j=2;j<n;j++){
  I a=z[j]+err;need(a.l>0&&a.h<1,"interior");
  p=p*(1-a);
 }
 I x=(u/(r+u))*(1-p);
 need(x.l>0&&(x*8).h<1,"ratio");
 return x;
}
int main(int argc,char **argv){
 envcheck();
 int lo=argc>1?atoi(argv[1]):7,hi=argc>2?atoi(argv[2]):2499;
 need(lo>=7&&lo<=hi&&hi<=4000,"comparison range");
 Outer out; I b=rate(out,lo);
 double x=1e5,y=1e5;
 for(int n=lo;n<=hi;n++){
  I t=rate(out,n+1);
  I f=(b-t)*n*(n+1),g=(t*(n+1)-b*n)*n*(n+1);
  if(f.l<=.01||g.l<=.1){printf("failed m=%d ",n);b.print("rho");t.print("next");f.print("drop");g.print("rise");puts("");return 1;}
  x=min(x,f.l);y=min(y,g.l);
  if(n<18||n%100==0||n==hi){printf("PASS m=%d ",n);b.print("rho");f.print("drop");g.print("rise");puts("");std::fflush(stdout);}
  b=t;
 }
 printf("PASS strict decrease of rho and increase of m*rho m=%d..%d lower=%.11g,%.11g\n",lo,hi,x,y);
}
