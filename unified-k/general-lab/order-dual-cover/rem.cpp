// Prints node remainders of random cells for rem.py. -DCOVER='"other.cpp"' tests another version.
#ifndef COVER
#define COVER "cover.cpp"
#endif
#define main cover_main
#include COVER
#undef main
int main(){IT=I(448146)*inv(I(100000));int n,ny,cells;double nu;Box b;
 while(scanf("%d %d %d %lf",&n,&ny,&cells,&nu)==4){for(int z=0;z<5;z++)if(scanf("%lf %lf",&b[z].l,&b[z].h)!=2)return 1;
  Grid g(n,ny);vector<vector<float>> rho,rn;remainder(b,g,nu,31,true,rho);nodes(g,rho,rn);
  while(cells--){int i,c,d,e;if(scanf("%d %d %d %d",&i,&c,&d,&e)!=4)return 1;double m=INF;
   if(i==0){for(int v:{d,d+1})m=min(m,double(rn[0][v]));printf("0 0 %.17g %.17g 1 1",g.p[d],g.p[d+1]);}
   else{bool last=i==N-1;for(int u:{c,c+1})for(int v:{last?n:d,last?n:d+1})for(int f:{e,e+1})m=min(m,double(rn[i][(size_t(u)*(n+1)+v)*(ny+1)+f]));
    printf("%.17g %.17g %.17g %.17g %.17g %.17g",g.p[c],g.p[c+1],last?1.:g.p[d],last?1.:g.p[d+1],g.e[e],g.e[e+1]);}
   printf(" %.17g\n",m);}}}
