"""Dyadic certificate for the unrestricted buyer support constant and the
integrated low-bidder comparison. See DOMINANCE.md and BUYER-RATE.md.
"""
from limit import (Profile, req, rat, ONE, ZERO, exp, hfun, endpoints, mul,
                   display, I)


class Buyer(Profile):
    def jet(self,x,n):
        # Taylor coefficients of R(q) G_0(q)/q^2.
        h=[hfun(x,self.Q)]
        R=[self.b*exp(self.r-x)]
        iv=[1/x]
        for j in range(n):
            h.append((h[j]-self.S*iv[j])/(j+1))
            iv.append(-iv[j]/x)
            R.append(-R[j]/(j+1))
        R[0]+=x-1
        R[1]+=1
        G=[self.S-x*h[0]]+[-x*h[j]-h[j-1] for j in range(1,n+1)]
        return mul(mul(R,G),mul(iv,iv))

    def moment(self,c,x):
        h=hfun(x,self.Q)
        g=self.S-x*h
        v=1-exp(self.r-x)/(1+self.r)
        tail=(1-v)*(g-1)+(v-c)*(h-1)
        return v,tail

    def shortfall(self,panels):
        c=rat('.05')
        v0,m0=self.moment(c,self.r)
        y=v0
        upper=0
        for i in range(panels):
            x=self.r+(self.Q-self.r)*(i+1)/panels
            next_y,tail=self.moment(c,x)
            req(c.hi<y.lo and y.hi<next_y.lo,'comparison domain')
            upper=max(upper,((m0-tail)/(y-c)).hi)
            y=next_y
        req(upper<rat('.97').lo,'buyer moment')
        print('PASS low moment ratio <=',display(I(upper),12),'panels',panels)

    def leading(self):
        Z=self.integrate(self.r,self.Q,256,n=16)
        coefficient=self.K*Z**2/(2*(1+self.K)**2*self.U)
        print('Z_b',display(Z,28))
        print('unrestricted buyer constant',display(coefficient,27))
        req((coefficient.hi-coefficient.lo)*10**24<ONE,'precision')
        req(coefficient.lo>rat('.06').hi and coefficient.hi<rat('.065').lo,
            'scale')


if __name__=='__main__':
    b=Buyer(endpoints())
    b.shortfall(256)
    b.leading()
    print('PASS buyer comparison and rate')
