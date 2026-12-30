"""Rigorous constants for expansion of C(rho) at large rho."""
from cells import Cells
from buyer import Buyer
from limit import (I, UNIT, ZERO, ONE, exp, hfun, sqrt, mul, div, rat, req,
                   endpoints, display)


class Endpoints(Cells):
    def jet(self,x,n):
        h=[hfun(x,self.Q)]
        inv=[1/x]
        w=[self.b*exp(self.r-x)]
        for j in range(n):
            h.append((h[j]-self.S*inv[j])/(j+1))
            inv.append(-inv[j]/x)
            w.append(-w[j]/(j+1))
        g=[self.S-x*h[0]]+[-x*h[i]-h[i-1] for i in range(1,n+1)]
        u=[a-b for a,b in zip(h,g)]
        part=[-t for t in w]
        part[0]+=1
        b=mul(part,mul(u,inv))
        b[0]+=self.J
        req(b[0].lo>0,'B > 0')
        if self.kind==0:
            return b
        w[0]+=x-1
        w[1]+=1
        a=mul(mul(w,g),mul(inv,inv))
        return div(mul(a,a),b)

    def coeffs(self,par):
        factor=sqrt(self.K/(2*self.U*(1+self.K)**2))
        b=factor*Buyer(par).integrate(self.r,self.Q,256)
        self.kind=0
        c=factor*self.integrate(self.r,self.Q,512)
        self.kind=1
        d=factor*self.integrate(self.r,self.Q,512)/24
        def terms(x):
            w,h,g=self.basic(x)
            slope,change,_,_=self.derived(x,w,h,g)
            a=(x-1+w)*g/x**2
            return b*sqrt(slope)/c,factor*sqrt(a)/change
        wa,ha=terms(self.r)
        wt,ht=terms(self.Q)
        gain=2*c**3*d/b**2
        scale=2*c**4/b**3
        amplitude=(ha+ht)/(36*sqrt(3*UNIT))
        for name,x in [('buyer constant',b**2),('seller correction',c**2),
                       ('cubic',gain),('fourth scale',scale),('constant',-b/24),
                       ('left frequency',wa),('right frequency',wt),
                       ('left magnitude',ha),('right magnitude',ht),
                       ('amplitude bound',amplitude),('gap',b/24-amplitude)]:
            print(name,display(x,24))
            req((x.hi-x.lo)*10**19<ONE,'precision '+name)
        req((b/24-amplitude).lo>0 and wa.hi<wt.lo,'strict jumps')
        req((c**2).hi<rat('.14').lo and gain.lo>0,'nonzero effect')
        print('PASS large-ratio expansion coefficients')


if __name__=='__main__':
    par=endpoints()
    Endpoints(par).coeffs(par)
