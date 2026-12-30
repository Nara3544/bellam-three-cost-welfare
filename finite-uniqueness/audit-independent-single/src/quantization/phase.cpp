// Leading constants for n=2^(m-1) and the two parities.
#include "../differences/formal.hpp"
using namespace dif;
namespace last_gap {
Path logarithm(const Path& x) {
    req(x.range().l.sign()>0 && x.j>0,"positive logarithm");
    Path dx=x.deriv(1)*inv(x);
    Path out=Path::make(x.j);
    for(int i=0;i<count;++i) {
        (*out.d)[i][0]=log(x.at(i,0));
        for(int j=1;j<=x.j;++j)(*out.d)[i][j]=dx.at(i,j-1)/j;
    }
    out.tight();
    (out.right()-out.left()).cut(dx.integral());
    return out;
}
void apply(Formal& o) {
    I r=o.r[0],Q=o.Q[0],C=o.C[0],K=o.K[0],d=o.d[0],M=o.mass[0],s=r/(1+r);
    I G=(r-1)*(M-1)+(1+Q)*log(Q/r)-(Q-r);
    G.cut((1+Q+d*M)/K);
    I chi=d*M/(s*(1+K)*(1+K)*G);
    Path q=coordinate(),b=o.b[0],v=o.v[0],t=o.v[1];
    Path F=3*logarithm(b)-logarithm(q);
    I k=(F*v).integral();
    Path centered=F-k;
    I variance=(centered*centered*v).integral();
    variance.cut((F*F*v).integral()-k*k);
    I slope=o.K[1]/((1+K)*(1+K));
    I saving=variance/(4*slope);
    req(variance.l.sign()>0 && slope.l.sign()>0,"positive variance and slope");
    I ends=F.right()*o.Q[1]/b.right()-F.left()*o.r[1]/b.left();
    I k1=ends+((F-3)*t).integral()-log(Q/r)/2;
    // Independent organization before using the length constraint.
    I alt=ends+(F*t).integral()+(F.left()-F.right())/2+
        (3*o.b[1]*v*v-inv(q)).integral();
    k1.cut(alt);
    I factor=exp(k1)*(1+r)/C*Q/(M*(1+r)*b.left());
    I odd=chi*factor/(b.right()*b.right()*b.right()*b.right());
    I even=odd*b.right();
    req(k.h.sign()<0 && odd.l.sign()>0 && even.l.sign()>0,"signs");
    auto emit=[](const char* label,I x) {
        req(x.rad2()<1e-22,"precision");
        x.print(label,28);puts("");
    };
    emit("variance ",variance);emit("slope ",slope);emit("saving ",saving);
    emit("root_ratio ",chi);emit("width_r ",b.left());emit("width_Q ",b.right());
    emit("log_rate ",k);emit("rate ",exp(k));emit("phase ",k1);
    emit("factor_odd ",odd);emit("factor_even ",even);
}
}
int main(int argc,char** argv) {
    init();auto z=estimate();
    geometry(z[0],z[1],argc>1?std::atoi(argv[1]):96,argc>2?std::atoi(argv[2]):40);
    Formal o(2,1,argc>3?std::atoi(argv[3]):4,z);
    for(int n=0;n<=1;++n){o.state(n);o.mesh(n);finish();}
    last_gap::apply(o);
    finish();
    puts("PASS one fewer buyer, continuous ratio and two parities");
}
