#include "kernel.hpp"
using namespace ch;
// dyadic test points. Each prefix has n equal widths v and the middle has
// length g. Only the source and the prefix need to come from a common path.
int main(){
 envcheck();
 for(int i=0;i<512;i++){
   int n=i%11,r=19+(117*i)%309,v=1+(13*i)%std::max(1,300/(n+1));
   int a=v+(43*i)%(256-v+1),b=a+(67*i)%(315-a+1),g=(17*i)%492;
   I s=I(r)/1024,q=I(r+n*v)/1024,f=I(a)/1024,h=I(b)/1024;
   I Z=q+f,p=Z+I(g)/1024;
   int u0=1024-(103*i)%652,w0=(39*i)%680,y0=1024-(83*i)%667,k0=(31*i)%914;
   I u=I(u0)/1024,W=I(w0)/1024,Y=I(y0)/1024,k=I(k0)/1024;
   Source a0=geom(Z,delta(f,q),u);
   V x=a0.X.apply(p,h,Y,W),y=a0.Y.apply(p,h,Y,W),z=prefix(k,p,h,Y,W);
   I m=mass(q,s,f,Z,u);
   std::printf("%d %d %d %d %d %d %d %d %d %d",n,r,v,a,b,g,u0,w0,y0,k0);
   for(auto t:{x.x,x.y,y.x,y.y,z.x,z.y})std::printf(" %.17g %.17g",t.l,t.h);
   std::printf(" %.17g\n",m.h);
 }
}
