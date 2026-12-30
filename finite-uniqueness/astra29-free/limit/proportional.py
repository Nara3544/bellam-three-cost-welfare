"""Interval calculation for the transition window and k/N -> 1.
Uses only integer/dyadic operations from limit.py and cells.py.
"""
from cells import Cells, hull
from limit import (I, ONE, ZERO, UNIT, display, endpoints, exp, hfun, inter,
                   mid, mul, rat, req, rng, sqrt)


class Window(Cells):
    def jet(self, x, n):
        h = [hfun(x, self.Q)]
        w = [self.b*exp(self.r-x)]
        ix = [1/x]
        ex = [exp(x-self.Q)]
        for j in range(n):
            h.append((h[j]-self.S*ix[j])/(j+1))
            w.append(-w[j]/(j+1))
            ix.append(-ix[j]/x)
            ex.append(ex[j]/(j+1))
        g = [self.S-x*h[0]] + [-x*h[j]-h[j-1] for j in range(1,n+1)]
        u = [a-b for a,b in zip(h,g)]
        pos = [-z for z in w]
        pos[0] += 1
        beta = mul(pos,mul(ix,u))
        beta[0] += self.J
        w[0] += x-1
        w[1] += 1
        if self.pair == (1,2):
            gm = g.copy()
            gm[0] -= 1
            g = [a-2*b for a,b in zip(g,mul(gm,ex))]
        alpha = mul(mul(w,g),mul(ix,ix))
        return [(a+b/self.pair[0])/2 for a,b in zip(alpha,beta)]

    def area(self, lo, hi, j, n, panels):
        if panels == 0:
            req(lo.lo == hi.lo and lo.hi == hi.hi, 'empty area')
            return ZERO
        self.pair = (j,n)
        return self.integrate(lo,hi,panels,16)

    def price(self, x, side):
        w,h,g = self.basic(x)
        d,d1,M,L = self.derived(x,w,h,g)
        if side == 1:
            return d/2, d1/2
        b = L*(1-M)
        b1 = (L - (h-g)/g**2)*(1-M)
        return (1+d)/(2*b)-2, (d1-(1+d)*b1/b)/(2*b)

    def cut(self, t, side):
        left = self.r if side == 0 else rat('.40')
        right = rat('.083') if side == 0 else self.Q
        req(self.price(left,side)[0].hi<t.lo and
            self.price(right,side)[0].lo>t.hi,'price bracket')
        for _ in range(11):
            c = mid(hull(left,right))
            y = self.price(c,side)[0]
            if y.hi<t.lo:
                left=c
            elif y.lo>t.hi:
                right=c
            else:
                break
        y=hull(left,right)
        for _ in range(10):
            c=mid(y)
            slope=self.price(y,side)[1]
            req(slope.lo>0,'price derivative')
            y=inter(y,c-(self.price(c,side)[0]-t)/slope)
        req((y.hi-y.lo)*10**40<ONE,'price cut precision')
        return y

    def left_right(self, t):
        a = self.cut(t,0)
        b = self.cut(t,1)
        l = self.area(self.r,a,1,2,24)
        h = self.area(b,self.Q,2,1,24)
        return l-sqrt((t+2)/(2*t+1))*h, h

    def stationary(self):
        # Isolate I_low(t) - sqrt((2+t)/(1+2t)) I_high(t).
        t = rng('1.7210','1.7212')
        req(self.left_right(I(t.lo))[0].hi<0 and
            self.left_right(I(t.hi))[0].lo>0,'balance bracket')
        for _ in range(4):
            c=mid(t)
            fc,hcenter=self.left_right(c)
            a0=self.cut(I(t.lo),0)
            a1=self.cut(I(t.hi),0)
            b0=self.cut(I(t.lo),1)
            b1=self.cut(I(t.hi),1)
            a=hull(a0,a1)
            b=hull(b0,b1)
            self.pair=(1,2)
            av=sqrt(self.jet(a,1)[0])
            self.pair=(2,1)
            bv=sqrt(self.jet(b,1)[0])
            # I_high varies by at most sup(bv) times the cut displacement.
            shift=(bv*I(b.hi-b.lo)).hi
            h=hcenter+I(-shift,shift)
            scale=sqrt((t+2)/(2*t+1))
            ap=self.price(a,0)[1]
            bp=self.price(b,1)[1]
            req(ap.lo>0 and bp.lo>0,'implicit price slopes')
            slope=av/ap+scale*bv/bp+3*h/(2*(2*t+1)**2*scale)
            req(slope.lo>0,'balance derivative')
            t=inter(t,c-fc/slope)
        req((t.hi-t.lo)*10**25<ONE,'balance precision')
        return t

    def result(self, label, price, lower=False, upper=False):
        # A non-degenerate interval for price may be wider than the scalar
        # root in cut(), so use monotonicity in the final enclosure.
        def cuts(side):
            return hull(self.cut(I(price.lo),side),self.cut(I(price.hi),side))
        x1=self.r if lower else cuts(0)
        x2=self.Q if upper else cuts(1)
        L=self.area(self.r,x1,1,2,0 if lower else 24)
        M=self.area(x1,x2,1,1,512)
        H=self.area(x2,self.Q,2,1,0 if upper else 96)
        b=L/sqrt(price+2)
        c=M/sqrt(price+1)
        d=H/sqrt(2*price+1)
        rho=(b+c+2*d)/(2*b+c+d)
        Z=(price+2)*b+(price+1)*c+(2*price+1)*d
        gamma=self.K*Z**2/((1+self.K)**2*self.U*(1+rho*price))
        change=lambda x: 1-exp(self.r-x)/(1+self.r)
        print('window position',label,flush=True)
        for key,value in [('t',price),('rho',rho),('C(rho)',gamma),
                          ('s1',change(x1)),('s2',change(x2)),('x1',x1),
                          ('x2',x2),('group 1:2 / N',b/(2*b+c+d)),
                          ('group 1:1 / N',c/(2*b+c+d)),
                          ('group 2:1 / N',d/(2*b+c+d))]:
            req((value.hi-value.lo)*10**22<ONE,'value precision '+key)
            print(key,display(value,25))
        return rho


if __name__=='__main__':
    p=Window(endpoints())
    lo=p.price(p.r,0)[0]
    hi=p.price(p.Q,1)[0]
    t=p.stationary()
    req(lo.hi<t.lo<t.hi<hi.lo,'prices strictly inside window')
    req(p.result('maximum rho',lo,lower=True).lo>ONE,'upper ratio')
    req(p.result('equal counts',t).contains(1),'equal counts')
    req(p.result('minimum rho',hi,upper=True).hi<ONE,'lower ratio')
    print('PASS three allocations, stationary price and transition window')
