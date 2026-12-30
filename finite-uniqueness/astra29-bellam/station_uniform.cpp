#include "station_end.hpp"
#include "energy.hpp"
#include "width.hpp"
int main(int argc,char**argv){
 envcheck();int n=argc>1?atoi(argv[1]):192; int div=argc>2?atoi(argv[2]):192;
 int pieces=argc>3?atoi(argv[3]):4;double margin=argc>4?atof(argv[4]):.055;
 int param=argc>5?atoi(argv[5]):512;
 need(n>=64&&div>=32&&pieces>=1&&param>0,"parameters");
 printf("uniform n=%d div=%d pieces=%d margin=%g param=%d\n",n,div,pieces,margin,param);
 Cover c(n,param);tighten(c,n,32);auto z=c.out;
 fflush(stdout);
 Bound b(n,z.r,z.A); b=profile(b,z.K,224,8,c); b.amax.print("a");b.sek.print("S2/A");puts("");fflush(stdout);
 double mindet=1,minscore=1; int nn=0,nok=0;
 std::function<bool(I,I,int)> rec=[&](I r,I A,int depth){
  if(!trim(r,A,c))return true;
  if(depth>=3){
   Grid g(b,r,A,z.K,div,0);
   g.compute(pieces,2); ++nn;
   Proof p(g,0);bool ok=p.run(g,margin)&&p.score>.025;
   if(ok){
    ++nok;mindet=min(mindet,p.determinant);minscore=min(minscore,p.score);
    r.print("r");A.print("A");printf("relative det %.5g final pivot %.5g\n",p.determinant,p.score);fflush(stdout);return true;
   }
   if(depth>=13){r.print("failed r");A.print("A");Proof t(g,2);t.run(g,margin);puts("");return false;}
  }
  if(2.5*r.wid()>A.wid()){
   double m=r.mid();return rec(I(r.l,m),A,depth+1)&&rec(I(m,r.h),A,depth+1);
  }
  double m=A.mid();return rec(r,I(A.l,m),depth+1)&&rec(r,I(m,A.h),depth+1);
 };
 bool ok=rec(z.r,z.A,0)&&nok>0;
 printf("%s m>=%d checks %d leaves %d relative det %.12g final pivot %.12g\n",ok?"PASS":"FAIL",n,nn,nok,mindet,minscore);
 return !ok;
}
