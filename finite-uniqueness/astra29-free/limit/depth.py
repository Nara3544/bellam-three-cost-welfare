"""Power-series certificate of the plateaux B_s between polynomial scales.
Only integers and 224-bit dyadic intervals. See DEPTH.md.
"""
from limit import (Profile, req, rat, ONE, UNIT, ZERO, exp, mid, mul, hfun,
                   endpoints, sqrt, display, I, expand, log)
from rarity import logpos
from math import factorial
from fractions import Fraction
import argparse


def arctan_inverse(k):
    value = ZERO
    for j in range(88):
        value += rat(Fraction((-1)**j, (2*j+1)*k**(2*j+1)))
    return expand(value,rat(Fraction(1,177*k**177)).hi)


PI=16*arctan_inverse(5)-4*arctan_inverse(239)
RAD=rat('.635')


def beta_initial(s):
    # B(3/2, 1+3(s-1)/2); num is twice the second argument.
    final=2+3*(s-1)
    num,beta=(1,PI/2) if final%2 else (2,2*UNIT/3)
    while num<final:
        beta=beta*num/(3+num)
        num+=2
    return beta


def beta_conv(kernel, source, s):
    # B(3/2+i, 1+3(s-1)/2+j). Each update factor lies in (0,1).
    out=[ZERO]*len(source)
    beta0=beta_initial(s)
    for j,c in enumerate(source):
        beta=beta0
        for i in range(len(source)-j):
            out[i+j]+=kernel[i]*c*beta
            beta=beta*(3+2*i)/(3*s+2+2*i+2*j)
        beta0=beta0*(3*s-1+2*j)/(3*s+2+2*j)
    return out


def sq_series(a):
    q=[sqrt(a[0])]
    for j in range(1,len(a)):
        e=sum((q[i]*q[j-i] for i in range(1,j)),ZERO)
        q.append((a[j]-e)/(2*q[0]))
    return q


def cube_root(v):
    req(v.lo>0,'positive cube root')
    def root(a):
        lo,hi=0,max(ONE,a)
        n=a*ONE*ONE
        while hi-lo>1:
            c=(lo+hi)//2
            if c**3>n:hi=c
            else:lo=c
        return lo
    return I(root(v.lo),root(v.hi)+1)


class Depth(Profile):
    def data(self,n):
        Q,r=self.Q,self.r
        req(r.lo>rat('.0678').hi and Q.lo>rat('.64').hi and
            Q.hi<rat('.641').lo and (self.b*exp(r)).lo>ONE and
            (self.b*exp(r-Q)).hi<ONE, 'analyticity hypotheses')
        # Coefficients in w = (Q-x) / .635
        g=[UNIT]
        h=UNIT
        inv=[1/sqrt(Q)]
        w=[self.b*exp(r-Q)]
        k=[UNIT]
        for i in range(n):
            inv.append(inv[i]*RAD*(2*i+1)/(Q*(2*i+2)))
            w.append(w[i]*RAD/(i+1))
            k.append(-k[i]*RAD*((1<<(i+2))-1)/(((1<<(i+1))-1)*(i+2)))
            next_h=RAD*(g[i]+i*h)/(Q*(i+1))
            g.append(RAD*(h-g[i])/(i+1))
            h=next_h
        w[0]+=Q-1
        w[1]-=RAD
        self.inv=inv
        self.root=mul(inv,sq_series(w))
        self.kernel=sq_series(k)
        self.buyer=mul(inv,sq_series(g))

    def integral(self,s):
        # integral in u=Q-x of u^(3s/2) times a holomorphic function of w.
        co=mul(self.root,self.buyer)
        length=self.Q-self.r
        delta=length/RAD
        req(delta.hi<ONE,'disk ratio')
        val=ZERO
        for i in reversed(range(len(co))):
            val=val*delta+2*co[i]/(2*i+3*s+2)
        # |A| <= 32; |B_0| <= 20; |B_s| <= (30^s/s!) |B_0|_max.
        M=rat(Fraction(32*20*30**s,factorial(s)))
        err=2*M*delta**len(co)/((1-delta)*(2*len(co)+3*s+2))
        return expand(val,err.hi)*length*sqrt(length)**(3*s)

    def run(self,deg,levels):
        self.data(deg)
        print('order',deg,'depth through',levels,'series radius .635')
        old=None
        for s in range(levels+1):
            if s:
                step=beta_conv(self.kernel,self.buyer,s)
                self.buyer=mul(self.inv,step)
            W=self.integral(s)
            B=W**2*self.K/(2*self.U*(1+self.K)**2)
            req(B.lo>0,'B_s positive')
            req((B.hi-B.lo)*10**18<B.lo,'relative enclosure')
            if s==0:
                req(B.lo>rat('.063725251156556248659461100').hi and
                    B.hi<rat('.063725251156556248659461102').lo,'buyer agreement')
            else:
                req(8*B.hi<old.lo,'drop')
            y=B
            exponent=0
            while y.hi<ONE:
                y*=10
                exponent+=1
            print('B',s,display(y,21),'e-'+str(exponent),flush=True)
            old=B
        print('PASS fractional integral coefficients')

    def asymptotic(self):
        Q,r=self.Q,self.r
        zeta=3*(cube_root(Q)**2-cube_root(r)**2)/2
        ratio=PI/4*(2*zeta/3)**3
        gamma=3+logpos(ratio)
        # prefactor after reindexing by d=s+1. See DEPTH.md.
        p0=cube_root(r)/(1+r)
        p1=cube_root(Q)*exp(r-Q)/(1+r)
        R0=self.d/self.K
        pref=(R0*(1+r)/r)*((1+r)*exp(Q-r)/Q)
        pref*=p1**2*sqrt(p1/p0)
        linear=self.K/(2*self.U*(1+self.K)**2)
        constant=linear*pref*2/(PI**2*zeta)
        print('zeta',display(zeta,26))
        print('logarithmic correction',display(gamma,26))
        print('asymptotic multiplier',display(constant,26))
        req(constant.lo>0 and (constant.hi-constant.lo)*10**24<ONE,
            'large depth precision')


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--degree',type=int,default=1152)
    ap.add_argument('--levels',type=int,default=12)
    args=ap.parse_args()
    p=Depth(endpoints())
    p.asymptotic()
    p.run(args.degree,args.levels)
