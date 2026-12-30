"""Independent floating point integration of (P33), depths zero through three.
A diagnostic only. The certified calculation is depth.py and does not read this.
"""
from math import cos,sin,pi,sqrt,exp,log
from pathlib import Path


def legendre(n):
    # Half the weights and shifted nodes for the unit interval.
    for i in range(1,n+1):
        x=cos(pi*(i-.25)/(n+.5))
        for _ in range(10):
            a,b=1.0,x
            for j in range(2,n+1):
                a,b=b,((2*j-1)*x*b-(j-1)*a)/j
            slope=n*(a-x*b)/(1-x*x)
            y=x-b/slope
            if y==x: break
            x=y
        yield ((x+1)/2, 1/((1-x*x)*slope*slope))


r=.0678725052130097568550694152078
Q=.6403607402131011290859994727181
k=4.037878172045274322786552878846
a=r/(1+r)
C=(1+r)*exp(Q-r)
T=1-1/C
g=k/(1+k)
d=C-1-Q
S=Q+1


def H(x):
    # Integrate H' = H - S/x directly from the upper endpoint by an
    # elementary power series for the exponential under the integral.
    t=u=1.0
    f=log(Q/x)
    for i in range(1,20):
        t*=-Q/i
        u*=-x/i
        f+=(t-u)/i
    return exp(x-Q)+S*exp(x)*f


H0=H(r)
U=S*log(Q/r)+1-Q+(r-1)*H0
D=(1+k)*U/(C*H0)


def value(nodes,s):
    # Physical cost variables, no fractional-integral kernel or Beta functions.
    def x(y):
        return r+log((1-a)/(1-y))

    # Smooth both endpoints. The nested integrals have a half-power at T.
    inner=[(sin(t*pi/2),w*pi/2*cos(t*pi/2)) for t,w in nodes]

    def rec(y,depth):
        z=x(y)
        if depth==0:
            return sqrt((S-z*H(z))/(H0*z*(1-y)))
        b=T-y
        q=1/((1-y)**1.5*sqrt(z))
        return 2*q*b**1.5*sum(w*t*t*rec(y+b*t*t,depth-1) for t,w in inner)

    def main(y):
        z=x(y)
        R=z-1+(1-r+d/k)*exp(r-z)
        return sqrt(g*R/(C*(1-y)*z))*rec(y,s)

    # Square substitution also at the outer upper endpoint.
    integral=2*(T-a)*sum(w*t*main(T-(T-a)*t*t) for t,w in nodes)
    return integral**2/(2*D)


if __name__=='__main__':
    logpath=Path(__file__).resolve().parents[1]/'results'/'depth.log'
    reference=[]
    for row in logpath.read_text().splitlines():
        if row.startswith('B '):
            fields=row.split()
            reference.append(float(fields[2][1:-1]+fields[-1]))
    if len(reference)<4:raise ValueError('depth.log incomplete')
    for n in (18,32):
        nodes=list(legendre(n))
        for s in range(4):
            result=value(nodes,s)
            relative=abs(result/reference[s]-1)
            print('nodes',n,'s',s,'value %.16g'%result,'relative error %.3g'%relative,
                  flush=True)
            if n==32 and relative>1e-10:
                raise ArithmeticError('cross-check')
    print('PASS numerical cross-check only')
