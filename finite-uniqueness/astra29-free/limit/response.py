"""Dyadic check for the nonzero response of the minimizing seller to a
single deleted buyer value. See DELETION.md. No precomputed interval is used.
"""
from limit import (Profile, I, req, rat, ONE, ZERO, UNIT, endpoints, display,
                   rng, mid, inter, mul, sqrt, log)
from rarity import logpos, logs, Weighted

class Response(Profile):
    def density(self,x,n):
        y=super().density(x,n)
        w=[-u-3*v for u,v in zip(logs([x,UNIT]+[ZERO]*(n-1)),logs(y))]
        w[0]-=self.mean
        return mul(y,mul(w,w) if self.square else w)

    def centered(self,x):
        e=self.jet(x,1)
        return -log(x)-3*logpos(e[0])/2-self.mean, -1/x-3*e[1]/(2*e[0])

    def partition(self,a,b,sign,slope=False):
        todo=[I(a.lo,b.hi)]
        leaves=0
        while todo:
            x=todo.pop()
            # Make an initial subdivision before evaluating ell.
            if x.hi-x.lo<ONE//400:
                f=self.centered(x)[int(slope)]
                if (sign*f).lo>0:
                    leaves+=1
                    continue
            c=mid(x)
            req(x.lo<c.lo<x.hi and x.hi-x.lo>ONE//(1<<32),'sign bisection')
            todo.extend([I(x.lo,c.lo),I(c.lo,x.hi)])
        return leaves

    def solve(self,par):
        p=Profile(par)
        Z=p.integrate(self.r,self.Q,512)
        self.mean=-Weighted(par).integrate(self.r,self.Q,512)/Z
        self.square=True
        variance=self.integrate(self.r,self.Q,512)/Z
        coeff=self.U*variance/(2*self.K*Z**2)
        for key,z in [('mean',self.mean),('variance',variance),('saving',coeff)]:
            print(key,display(z,25))
            req((z.hi-z.lo)*10**22<ONE,key)
        req(variance.lo>0 and coeff.lo>0,'nonzero response')
        self.square=False
        parts=[self.r,rat('.12'),rat('.13'),rat('.44'),rat('.45'),self.Q]
        counts=[self.partition(a,b,s,j%2) for j,(a,b,s) in
                enumerate(zip(parts,parts[1:],[-1,1,1,-1,-1]))]
        print('PASS centered signs - rising + falling -',counts)
        left=rat('.265')
        base=self.integrate(self.r,left,256)
        area=lambda t:base+self.integrate(left,t,8)
        x=rng('.266','.275')
        req(area(I(x.lo)).hi<0<area(I(x.hi)).lo,'crossing')
        for _ in range(6):
            c=mid(x)
            # Split to keep the derivative away from zero.
            lo=x.lo
            ds=[]
            for i in range(1,65):
                hi=x.lo+(x.hi-x.lo)*i//64
                y=I(lo,hi)
                ds.append(self.centered(y)[0]*sqrt(self.jet(y,1)[0]))
                lo=hi
            d=I(min(t.lo for t in ds),max(t.hi for t in ds))
            req(d.lo>0,'positive area derivative')
            x=inter(x,c-area(c)/d)
        rank=p.integrate(self.r,x,256)/Z
        for key,z in [('crossing q',x),('crossing rank',rank)]:
            print(key,display(z,24))
            req((z.hi-z.lo)*10**20<ONE,key)
        print('PASS response magnitude and sign change')

if __name__=='__main__':
    par=endpoints()
    Response(par).solve(par)

