#!/usr/bin/env python3
"""Checks on variable densities and directions by independent numerical integration."""
from bisect import bisect_right
from math import exp, expm1, log, log1p, fsum
from random import Random
from check import quad

def study(nodes,g,M,h=None):
    z,b=nodes[0],nodes[-1]
    K=4.038
    lengths=[y-x for x,y in zip(nodes,nodes[1:])]
    n=len(g)
    t=fsum(p*y for p,y in zip(g,lengths))
    T=1-t
    q=[T-z]
    for p,y in zip(g,lengths):
        q.append(q[-1]-y*(1-p))
    def i(x):return min(n-1,bisect_right(nodes,x)-1)
    def Q(x):
        j=i(x)
        return q[j]-(x-nodes[j])*(1-g[j])
    t0=[1.]
    def ratio(j,x):
        # f(x)/f(left end of piece).
        r=g[j]
        y=(x-nodes[j])/q[j]
        if r==1:return exp(y)
        return exp(-r/(1-r)*log1p(-y*(1-r)))
    for j in range(n):
        t0.append(t0[-1]*ratio(j,nodes[j+1]))
    def f(x):return t0[i(x)]*ratio(i(x),x)
    def step(fun,j):
        return quad(fun,nodes[j],nodes[j+1])
    def integrate(fun):
        return fsum(step(fun,j) for j in range(n))
    def allinteg(fun):
        left=[0.]
        for j in range(n):
            left.append(left[-1]+step(fun,j))
        def sub(x):
            j=i(x)
            return left[j]+quad(fun,nodes[j],x)
        return sub
    W=allinteg(lambda x:1/(x*x*f(x)))
    F=allinteg(f)
    tail=W(b)+(1/b-1)/f(b)
    def B(x):return f(x)*(tail-W(x))
    V=T*t0[-1]
    d=(V*(1+M/T)-1)/K
    if d>=z: return None
    H=1/z-B(z)
    excess=t/z+1-H
    def u(x):return (z-d+F(x))/f(x)
    sv=log(1/d)-(log(z/d)+d/z-1)-integrate(lambda x:u(x)/(x*x))
    sv-= -log(b)+(u(b)-b)*(1/b-1)
    value=sv-1+M*(1-d/z)*excess
    if h is None:return value
    U=M*excess/z
    lam=(1/K+d)*(H+U)
    L=M*(1-d/z)/z-V*M*(H+U)/(K*T*T)
    def us(x):return u(x)-M*(1-d/z)/f(x)
    def P(x):return (Q(x)+us(x))*B(x)-us(x)*Q(x)/x**2
    def pd(x):return 2*g[i(x)]*B(x)-2*Q(x)*(x-us(x))/x**3
    I=integrate(lambda x:x*g[i(x)]*B(x)/Q(x))
    assert abs(I-d*H-(sv-1))<5e-12
    assert abs(P(b)-P(z)-integrate(pd))<2e-11
    assert abs((H-1)-integrate(lambda x:g[i(x)]*B(x)/Q(x)))<5e-12
    V1=exp(log(1-z)+integrate(lambda x:1/Q(x)-1/(1-x)))*T/(T-z)
    assert abs(V-V1)<1e-12
    # Independent sensitivity comparison with the block of the same V,T.
    q0=t/log(V/T)
    a0=T-q0
    H0=exp(-t/q0)+quad(lambda x:exp((a0-x)/q0)/(x*q0),a0,a0+t)
    assert a0>=z-1e-12 and H0<H+1e-10
    dh=allinteg(lambda x:h[i(x)])
    dt=dh(b)
    start=z/(T*(T-z))
    deriv1=L*dt-lam*start*dt+integrate(lambda x:
        us(x)*B(x)*h[i(x)]/Q(x)+(us(x)*B(x)*g[i(x)]-lam)*(dt-dh(x))/Q(x)**2)
    gamma0=us(z)*B(z)/Q(z)-lam*start+L
    deriv2=gamma0*dt+integrate(lambda x:(P(x)-lam)*(dt-dh(x))/Q(x)**2)
    assert abs(deriv2-deriv1)<1e-11
    return deriv2

def test():
    rng=Random(123087)
    counts=[0,0]
    for k in range(100):
        z=rng.uniform(.066,.18)
        b=rng.uniform(.3,.55)
        n=rng.randrange(2,9)
        nodes=[z+(b-z)*i/n for i in range(n+1)]
        g=[rng.uniform(.02,.98) for _ in range(n)]
        if k%2==0:g[0]=1.
        if k%4==0:g[-1]=0.
        h=[rng.uniform(-.8,.8) if 0<p<1 else 0. for p in g]
        if not any(h):continue
        for u,M in enumerate((0.,rng.uniform(.001,.085))):
            v=study(nodes,g,M,h)
            if v is None:continue
            eps=.0004
            def val(i):
                return study(nodes,[x+i*eps*y for x,y in zip(g,h)],M)
            w=(val(-2)-8*val(-1)+8*val(1)-val(2))/(12*eps)
            assert abs(v-w)<2e-10,(v,w,g,h,M)
            counts[u]+=1
    assert min(counts)>65
    print('PASS direct integral vs adjoint and integrated variation',*counts)
    print('PASS block H lower bound, P derivative and score, five-point differences < 2e-10')
if __name__=='__main__':
    if not __debug__: raise ValueError('enable assertion checks')
    test()
