// Optional cross-run. No Taylor or atanh expansions from interval.hpp.
// Included only in a temporary tree produced by mpverify.py.
#pragma once
#include <mpfr.h>

struct Special {
 mpfr_t x,v,t;
 Special(){mpfr_inits2(96,x,v,t,(mpfr_ptr)0);}
 ~Special(){mpfr_clears(x,v,t,(mpfr_ptr)0);}
 Special(const Special&)=delete;
 I evaluate(int kind,double a){
  mpfr_set_d(x,a,MPFR_RNDN);
  if(kind==3){
   // chi(a) = -log1p(-a)-a, both subtractions before binary64 conversion
   mpfr_neg(v,x,MPFR_RNDN);
   mpfr_log1p(v,v,MPFR_RNDD);
   mpfr_add(t,v,x,MPFR_RNDD);
   double h=-mpfr_get_d(t,MPFR_RNDD);
   mpfr_nextabove(v);
   mpfr_add(t,v,x,MPFR_RNDU);
   return I(max(0.,-mpfr_get_d(t,MPFR_RNDU)),h);
  }
  if(kind==0)mpfr_exp(v,x,MPFR_RNDD);
  else if(kind==1)mpfr_log(v,x,MPFR_RNDD);
  else if(kind==2){mpfr_neg(t,x,MPFR_RNDN);mpfr_eint(v,t,MPFR_RNDD);}
  else mpfr_const_euler(v,MPFR_RNDD);
  double lo=mpfr_get_d(v,MPFR_RNDD);
  mpfr_nextabove(v);
  double hi=mpfr_get_d(v,MPFR_RNDU);
  need(std::isfinite(lo)&&std::isfinite(hi),"mpfr range");
  return {lo,hi};
 }
};

template<int kind> I pointMP(double a){
 static Special m;
 struct Entry{double a=NAN;I val;};
 static std::array<Entry,1<<17> table;
 U64 k=std::bit_cast<U64>(a);
 k^=k>>29;k*=0x9e3779b97f4a7c15ULL;
 Entry& z=table[k>>(64-17)];
 if(z.a!=a){z.val=m.evaluate(kind,a);z.a=a;}
 return z.val;
}
inline I expPoint(double x){return pointMP<0>(x);}
inline I logPoint(double x){need(x>0,"log domain");return pointMP<1>(x);}
inline I expI(I a){return {expPoint(a.l).l,expPoint(a.h).h};}
inline I logI(I a){return {logPoint(a.l).l,logPoint(a.h).h};}
inline I ell(I a){return -logI(1-a);}
inline I excessPoint(double a){
 need(a>=0&&a<1,"chi domain");if(!a)return I(0);
 return pointMP<3>(a);
}
inline I excess(I a){return {excessPoint(a.l).l,excessPoint(a.h).h};}
inline I eis(I a){
 // E_i(-t)-gamma-log(t) decreases on t>0.
 need(a.l>0,"eis domain");
 return { (pointMP<2>(a.h)-pointMP<4>(0)-logPoint(a.h)).l,
          (pointMP<2>(a.l)-pointMP<4>(0)-logPoint(a.l)).h };
}
