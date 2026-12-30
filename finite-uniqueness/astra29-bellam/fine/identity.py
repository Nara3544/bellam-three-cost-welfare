"""Numerical regression by solving the pre-simplification ODEs (E3),(E4).

Use a Taylor series in physical position and four separate components:
0,1,2 are coefficients through depth two; the last is the untruncated value.
No closed integrals and no differentiated formula from the C++ code.
This is not the interval proof.
"""
from decimal import Decimal as D,getcontext
from pathlib import Path
import subprocess,sys,re
getcontext().prec=76
z=D(0);o=D(1)
def ini(c):
    return [c,z,z,c]
def mul(x,y):
    return [sum(x[i]*y[j-i] for i in range(j+1)) for j in range(3)]+[x[3]*y[3]]
def shift(x):
    return [z,x[0],x[1],x[3]]
def step(s,end):
    t=s
    while t!=end:
        h=min(t/10,end-t) if end>t else max(-t/10,end-t)
        yield t,h
        t+=h
def add(x,y):
    return [a+b for a,b in zip(x,y)]
def sub(x,y):
    return [a-b for a,b in zip(x,y)]
def prod(x,t):
    return [a*t for a in x]
def evolution(r,Q,K,d):
    u,p=ini(-d),ini(z)
    for s,h in step(r,Q):
        a,b,v=u,p,ini(z)
        # a,b are already multiplied by h**j.  v is the series for a/q.
        for j in range(60):
            v=prod(sub(a,prod(v,h)),o/s)
            c=shift(v if j else add(v,ini(K)))
            a,b=prod(b,h/(j+1)),prod(sub(c,b),h/(j+1))
            u,p=add(u,a),add(p,b)
    return u,p
def action(q,Q):
    m=j0=t=ini(o)
    for s,h in step(Q,q):
        a,b,c,v=m,j0,t,ini(z)
        for j in range(60):
            v=prod(sub(b,prod(v,h)),o/s)
            a,b,c=(prod(shift(v),-h/(j+1)),prod(sub(b,a),h/(j+1)),
                   prod(sub(c,b),2*h/(j+1)))
            m,j0,t=add(m,a),add(j0,b),add(t,c)
    return m,j0,t
def val(r,L,K):
    Q=r+L
    u,p=evolution(r,Q,K,(1+r)*L.exp()-1-Q)
    return sub(ini(1+Q),add(u,p))
def local(r,L,q,K):
    Q=r+L
    d=(1+r)*L.exp()-1-Q
    uQ,_=evolution(r,Q,K,d)
    mr=action(r,Q)[0]
    c=add(sub(mr,ini(o)),shift(add(ini(K),prod(uQ,1/Q))))
    def eval(a):
        u,p=evolution(r,a,K,d)
        m,j,t=action(a,Q)
        b=sub(shift(add(ini(K),prod(u,1/a))),p)
        U=sub(prod(p,a),u)
        return add(c,add(mul(b,sub(m,j)),prod(mul(shift(U),sub(prod(t,2),j)),1/(a*a))))
    h=D('1e-14')
    return eval(q),prod(sub(eval(q+h),eval(q-h)),1/(2*h))
def hess(r,L,K):
    h=D('1e-14')
    center=val(r,L,K)
    def f(x,y):
        def at(t):
            return val((1+r)*(x*t/(1+r)).exp()-1,L+(y-x)*t,K)
        return prod(sub(add(at(h),at(-h)),prod(center,2)),1/(h*h))
    rr,qq,diag=f(1,0),f(0,1),f(1,1)
    return rr,prod(sub(sub(diag,rr),qq),D('.5')),qq
def mode(x,k):
    a,b=x[3],sum(x[:3])
    return [a,b,a-D('.912')*b][k]
def run(cmd):
    cases=[(5,90,6,403),(12,118,77,436),(20,127,20,403),
           (31,180,110,436),(49,228,49,403),(49,228,52,436),
           (50,231,261,403),(70,243,227,436),(82,252,334,403),
           (81,145,140,436)]
    everything=''.join(' '.join(map(str,row))+'\n' for row in cases)
    lines=iter(subprocess.check_output([cmd],input=everything,text=True).splitlines())
    count=0
    for i,j,k,n in cases:
        r,L,q,K=D(i)/256,D(j)/256,D(k)/256,D(n)/100
        a,b=local(r,L,q,K)
        test=(a,b,a,b,*hess(r,L,K))
        for m in range(3):
            out=re.findall(r'\[([^,]+),([^\]]+)\]',next(lines))
            assert len(out)==len(test)
            for pos,((lo,hi),v) in enumerate(zip(out,test)):
                x=mode(v,m)
                assert D(lo)<=x<=D(hi),(i,j,k,n,m,pos,lo,x,hi)
                assert D(hi)-D(lo)<D('1e-5')*(1+abs(x))
                count+=1
    assert next(lines,None)==None
    print('PASS numerical Taylor propagation vs closed forms, values and positions',len(cases),'modes 3 enclosures',count)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('requires assertions')
    run(sys.argv[1] if len(sys.argv)>1 else str(Path(__file__).resolve().parent.parent/'scratch/fine_identity'))
