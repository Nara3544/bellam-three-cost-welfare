"""Dyadic interval check for a second and later deletion.
Uses no precomputed endpoint, mesh, or deletion data.
"""
from limit import Profile, I, ONE, req, rat, endpoints, rng, inter, mid, sqrt, display, exp


class Cost(Profile):
    def grad(self,x):
        y=self.jet(x,2)
        return 2*y[0]+3*x*y[1],5*y[1]+6*x*y[2]

    def check(self,a,b,i,sign):
        todo=[I(a.lo,b.hi)]
        count=0
        while todo:
            x=todo.pop()
            if x.hi-x.lo<=ONE//400 and (self.grad(x)[i]*sign).lo>0:
                count+=1
                continue
            p=mid(x)
            req(x.lo<p.lo<x.hi and x.hi-x.lo>ONE//(1<<32),'split')
            todo.extend([I(x.lo,p.lo),I(p.hi,x.hi)])
        return count

    def result(self):
        a,b=rat('.217'),rat('.218')
        print('sign cells',self.check(self.r,a,0,-1),self.check(a,b,1,1),self.check(b,self.Q,0,1))
        x=rng('.217','.218')
        for _ in range(9):
            c=mid(x)
            d=self.grad(x)[1]
            if d.lo<=0:
                ds=[self.grad(I(x.lo+(x.hi-x.lo)*n//32,x.lo+(x.hi-x.lo)*(n+1)//32))[1] for n in range(32)]
                d=I(min(z.lo for z in ds),max(z.hi for z in ds))
            req(d.lo>0,'positive second derivative at minimum')
            x=inter(x,c-self.grad(c)[0]/d)
        req(x.hi-x.lo<ONE//10**44,'minimum width')
        Z=self.integrate(self.r,self.Q,512)
        s=self.integrate(self.r,x,256)/Z
        b=lambda t: Z/sqrt(self.jet(t,1)[0])
        h=lambda t: t/(b(t)**3)
        A,B,C=h(self.Q),h(self.r),2*h(x)
        req(A.hi<B.lo<C.lo and B.hi<C.lo,'optimal order')
        # Factors of the common scale p_A m^4 Pi (odd) or p_A m^5 Pi (even).
        po=exp(self.r-self.Q)/(1+self.r)/b(self.Q)
        pe=po/b(self.Q)
        for name,z in (('Z',Z),('minimum q',x),('minimum rank',s),
                       ('h(Q)',A),('h(r)',B),('twice h(min)',C),
                       ('twice h(min) - h(r)',C-B),('odd factor',po),('even factor',pe)):
            print(name,display(z,24))
            req((z.hi-z.lo)*10**21<ONE,name)
        print('PASS consecutive deletions and limiting rank')

if __name__=='__main__':
    Cost(endpoints()).result()

