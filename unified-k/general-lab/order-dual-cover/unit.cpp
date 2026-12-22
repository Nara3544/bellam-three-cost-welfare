// Prints interval jets of the reward factor G and of exp for unit.py.
#define main cover_main
#include "cover.cpp"
#undef main
int main(){IT=I(448146)*inv(I(100000));int i,k;double nu;double a[7],b[7];
 while(scanf("%d %d %lf",&i,&k,&nu)==3){for(int z=0;z<7;z++)if(scanf("%lf %lf",a+z,b+z)!=2)return 1;
  try{array<J,7>x;for(int z=0;z<7;z++)x[z]=J(I(a[z],b[z]));x[k].d=I(1);
   J g=Gfun<J>(i,x[0],x[1],x[2],x[3],x[4],x[5],x[6],nu,J(IT));I e=iexp(I(-a[2]*7,-a[2]*7));
   printf("%.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n",g.v.l,g.v.h,g.d.l,g.d.h,g.e.l,g.e.h,e.l,e.h);}catch(Bad&){puts("bad");}}}
