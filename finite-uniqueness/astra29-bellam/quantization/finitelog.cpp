// Numerical checks of the last-point formula at the actual optimal coordinates.
#define ASTRA_LAW_LIBRARY
#include "../law/finite.cpp"
#undef ASTRA_LAW_LIBRARY
void run_example(int m,Outer& outer) {
    Guess z;
    Value v(m,outer,&z);
    Vec a(m+1),q(m+1),p(m+1);
    for(int j=0;j<=m;++j)a[j]=I(z[j])+ball(v.loc);
    q[0]=a[0];p[0]=inv(1+q[0]);
    for(int i=1;i<=m;++i) {
        q[i]=q[i-1]+a[i];
        p[i]=p[i-1]*(1-a[i]);
    }
    I C=inv(p[m]),d=C-1-q[m],M0=law::moments(a,q)[0];
    I K=v.odds.wide(),G=(C+d*(M0-1))/K;
    I mass=logI(a[m]/q[m-1]),eta=0;
    for(int i=m-2;i>=1;--i) {
        eta=a[i+1]*(1-eta);
        mass=mass+logI(a[i]*eta/(q[i]-a[i]*eta));
    }
    int parity=(m%2==0);
    I left=logI(p[m-1]);
    for(int i=1;i<=m-2+parity;i++)left=left+logI(a[i]/(1-a[i]));
    I x=1-p[1]-a[1]*p[0]*eta;
    I g=left.h<-30?I(0,expI(-30).h):expI(left);
    I last=x-g;
    need(last.l>0&&eta.l>0,"adjacent positive points");
    // First-order upper bound, before division by 1 + the relative increase in D.
    I logUpper=mass+left+logI(d/(sq(1+K)*G*last));
    I rate=I(-438710679974284.,-438710679974282.)/1.e15;
    I coefficient=parity?I(18301664101161.,18301664101163.)/1.e15:
                         I(25648171496649.,25648171496652.)/1.e15;
    I predicted=-(3*m-5+parity)*logI(m)+m*rate+logI(coefficient);
    I ratio=expI(logUpper-predicted);
    need((ratio-1).mag()<10./m,"observed small discrepancy at sampled sizes");
    printf("PASS m=%d log-mass=[%.17g,%.17g] log-gap=[%.17g,%.17g] log-upper=[%.17g,%.17g] ratio=[%.17g,%.17g]\n",
           m,dn((mass-logI(M0)).l),up((mass-logI(M0)).h),dn(left.l),up(left.h),
           dn(logUpper.l),up(logUpper.h),dn(ratio.l),up(ratio.h));
    std::fflush(stdout);
}
int main(){
    envcheck();Outer outer;
    for(int m:{7,8,15,16,31,32,63,64,127,128,255,256,511,512,1023,1024,2047,2048})
       run_example(m,outer);
    puts("PASS 18 independent finite logarithm checks");
}
