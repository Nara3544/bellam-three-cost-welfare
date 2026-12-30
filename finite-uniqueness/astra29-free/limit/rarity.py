"""Dyadic enclosures for the one-missing-value asymptotics in ONE-LESS.md."""
from limit import (Profile, req, rat, ONE, ZERO, UNIT, LOG2, endpoints,
                   log, div, deriv, mul, display)

def logpos(x):
    req(x.lo>0,'log domain')
    n=max(0,x.hi.bit_length()-ONE.bit_length())
    return log(x/(1<<n))+n*LOG2

def logs(y):
    return [logpos(y[0])]+[a/i for i,a in enumerate(div(deriv(y),y)[:-1],1)]

class Weighted(Profile):
    def density(self,x,n):
        root=super().density(x,n)
        lq=logs([x,UNIT]+[ZERO]*(n-1))
        lr=logs(root)
        return mul(root,[q+3*r for q,r in zip(lq,lr)])

def constants():
    par=endpoints()
    p=Profile(par)
    Z=p.integrate(p.r,p.Q,512)
    V=Weighted(par).integrate(p.r,p.Q,512)
    chi=3*logpos(Z)-V/Z
    a=p.r/(1+p.r)
    C=p.d+p.S
    D=(p.S+p.d*p.hg+p.U)/(C*p.hg)
    B=p.d/C/((p.K+1)*a*D)
    for key,value in [('Z',Z),('V',V),('chi',chi),('D',D),('leading',B)]:
        print(key,display(value,26))
        req((value.hi-value.lo)*10**23<ONE,"width "+key)
    print('PASS rarity coefficient and reserve constant')
    return par,Z,chi,B

if __name__=='__main__':
    constants()
