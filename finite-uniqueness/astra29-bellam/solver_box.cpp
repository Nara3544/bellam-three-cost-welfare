// A simple domain with weakly increasing hazards, for the bit-complexity theorem.
#include "width.hpp"
int main(){
 envcheck();
 int n=2048;
 Cover outer(192,2048),focus(n,4096);
 auto &z=outer.out;
 Bound b(192,z.r,z.A);b=profile(b,z.K,224,8,outer);
 auto &t=focus.out;
 need(witness(n,t.K.h).h<0,"focus witness");
 auto endpoints=[](int a,int h){return std::pair<I,I>{I(a)/10000,I(h)/10000};};
 auto [rl,rh]=endpoints(665,695);
 auto [al,ah]=endpoints(5680,5750);
 auto [kl,kh]=endpoints(40250,40410);
 need(t.r.l>rl.h&&t.r.h<rh.l&&t.A.l>al.h&&t.A.h<ah.l&&t.K.l>kl.h&&t.K.h<kh.l,"focus inclusion");
 I r(rl.l,rh.h),A(al.l,ah.h),K(kl.l,kh.h);
 need(z.r.has(r)&&z.A.has(A)&&z.K.has(K),"outer inclusion");
 for(size_t i=0;i<outer.lines.size();i++)
  need(outer.lines[i].has(A-Cover::M[i]*r),"strip");
 I w=I(4)/(5*n);
 need(w.h<b.amax.h&&w.h<b.sek.h&&w.h<(b.bet.h*r).l&&w.h<(A/(b.N-b.L)).l,"simple width");
 for(auto [f,g]:b.lines)need(g>=0&&w.h<(I(f)/b.N).l,"profile slope");
 // hbound for the whole path uses bd.A * bd.sek / A_ as a mean cap.
 // Since bd.A.h >= A_.l, this is also above w, regardless of order.
 w.print("max_width=");b.amax.print("alpha=");b.bet.print("beta=");b.sek.print("S2/A=");puts("");
 printf("PASS solver box m>=%d nondecreasing r=[.0665,.0695] A=[.568,.575] K=[4.025,4.041]\n",n);
}
