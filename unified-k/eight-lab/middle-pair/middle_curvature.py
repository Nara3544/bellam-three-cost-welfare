
"""Exact interval certificate for the third derivative of an activated normalized raw prefix."""
from fractions import Fraction as Q

S=1 << 44
class I:
    __slots__=("a","b")
    def __init__(self,a,b=None,raw=False):
        if raw:
            self.a,self.b=a,b
        else:
            if b is None:b=a
            a=Q(a);b=Q(b)
            self.a=(a.numerator*S)//a.denominator
            self.b=-((-b.numerator*S)//b.denominator)
    def __add__(x,y):
        if not isinstance(y,I):y=I(y)
        return I(x.a+y.a,x.b+y.b,True)
    __radd__=__add__
    def __neg__(x): return I(-x.b,-x.a,True)
    def __sub__(x,y): return x+-y
    def __rsub__(x,y):return -x+y
    def __mul__(x,y):
        if not isinstance(y,I):y=I(y)
        a,b=x.a,x.b;c,d=y.a,y.b
        if a>=0 and c>=0:return I(a*c//S,-((-b*d)//S),True)
        z=[a*c,a*d,b*c,b*d]
        return I(min(z)//S,-((-max(z))//S),True)
    __rmul__=__mul__
    def __truediv__(x,y):
        if not isinstance(y,I):y=I(y)
        if y.a<=0:raise ArithmeticError
        return x*I(S*S//y.b,-((-S*S)//y.a),True)
    def __rtruediv__(x,y):return I(y)/x

ONE=I(1);ZERO=I(0)

def positive(q):
    return I(max(0,q.a),max(0,q.b),True)

def n(a,s,r,delta):
    # Rational jet uses normalized coefficients (e+s)^j n^(j)/j!.
    Q=r+sum(a)+s
    if not a:
        z=delta/Q
        return ONE-z,z,-z,z
    inv=ONE/Q
    # Start with the exact standalone n0=1−D/(e+s); only then add child jets.
    z=delta*inv
    C=[ZERO,ZERO,ZERO,ZERO]
    h=ONE
    for i in range(len(a)-1,-1,-1):
        h1=a[i]*h
        arg=h1*(1-s)
        g=a[i]*positive(ONE-h*(ONE-s))
        Q_child=r+sum(a[:i])+arg
        slope=(Q*h1)/Q_child
        B=n(a[:i],arg,r,delta)
        power=ONE
        gh=g*inv
        for j in range(4):
            C[j]+=gh*power*B[j]
            if j<3:C[j+1]+=h1*power*B[j]
            power=power*(-slope)
        h=h*(1-a[i])
    for j in range(1,4):C[j]=C[j]-C[j-1]
    C[0]=C[0]+ONE-z; C[1]+=z; C[2]-=z; C[3]+=z
    return C

def act(a,s,r):
    q=1-s
    for u in a:q*=1-u
    return (1+r)*(1/q-1)-sum(a)-s

def go(m=3, depthcap=75,max_boxes=2000000):
    AHI=(S*403)//512
    box = tuple([I(0,Q(3,10))]*m+[I(Q(19,1000),Q(15,64)),I(0,Q(447,1000))])
    K=I(Q(91,20))
    todo=[(box,0)]
    good=[0,0,0,0,0]
    # Integer split priorities: r is most sensitive near its lower boundary.
    max_depth=0
    while todo:
        x,depth=todo.pop()
        if depth>max_depth:max_depth=depth
        r,s=x[-2:]; a=x[:-2]
        # Arc consistency on ordering and total sum: replacing a box by a smaller box only
        # removes values violating at least one of these known linear constraints.
        lows=[t.a for t in a]+[s.a]; ups=[t.b for t in a]+[s.b]
        for i in range(1,m):lows[i]=max(lows[i-1],lows[i])
        base=sum(lows)
        if base>AHI:good[0]+=1;continue
        for i in range(m+1):ups[i]=min(ups[i],AHI-base+lows[i])
        for i in range(m-2,-1,-1):ups[i]=min(ups[i+1],ups[i])
        if any(l>u for l,u in zip(lows,ups)):good[0]+=1;continue
        a=tuple(I(lows[i],ups[i],True) for i in range(m))
        s=I(lows[-1],ups[-1],True)
        x=a+(r,s)
        # d is coordinatewise increasing in hazards and r, so evaluate at the box minimum.
        rlo=I(r.a,r.a,True); slo=I(s.a,s.a,True)
        alo=tuple(I(t.a,t.a,True) for t in a)
        amin=act(alo,slo,rlo).a
        # Activation at any r requires (1+r)*(1/q-1)-A <= 4.55 r.
        # The left side minus 4.55 r increases with each hazard. At lowest hazards,
        # use r_hi if the coefficient of r is nonpositive, and r_lo otherwise.
        p0=ONE-slo
        for h in alo:p0*=1-h
        c0=(ONE/p0-1).a
        # c0 is a lower bound and exact D_lower is monotone in each coordinate.
        def ln(rend):
            # 20 S^2 times an exact lower bound for d(prefix + s) - (91/20) r,
            # evaluated on the positively rounded domain minima and `rend`.
            return 20*((S+rend)*c0-(sum(y.a for y in alo)+slo.a)*S)-S*rend*91
        left=min(ln(r.a),ln(r.b))
        if left>0:good[1]+=1;continue
        lo=positive(I(amin,amin,True)/K)
        # The argument bound follows from J_u=u+(1-u)v(1-w), w>=v.
        # Since u,v<=.3, J_u<=.3+.7*.21=.447 (sharper bounds are optional).
        if lo.a>r.b:
            good[1]+=1;continue
        if a[-1].b<=S//1000 and s.b<=S//1000:
            good[4]+=1;continue
        # Every feasible delta lies between these two constant dyadic endpoints.
        # Since the raw recursion is affine in delta, check both endpoints.
        if n(a,s,r,I(lo.a,lo.a,True))[3].a>=0 and n(a,s,r,I(r.b,r.b,True))[3].a>=0:
            good[2]+=1;continue
        if depth==depthcap:
            print('unresolved',depth,[(t.a/S,t.b/S) for t in x],
                  good,len(todo),flush=True)
            raise ArithmeticError('depth cap')
        i=max(range(m+2),key=lambda i:(x[i].b-x[i].a)*([10]*m+[20,7])[i])
        mid=(x[i].a+x[i].b)//2
        v1=I(x[i].a,mid,True);v2=I(mid,x[i].b,True)
        todo.extend([(x[:i]+(v1,)+x[i+1:],depth+1),(x[:i]+(v2,)+x[i+1:],depth+1)])
        good[3]+=1
        if good[3]%10000==0:print('running',good,len(todo),flush=True)
        if good[3]>max_boxes:raise ArithmeticError(('budget',good,len(todo)))
    if sum(good[:3])+good[4]!=good[3]+1:raise ArithmeticError('box accounting')
    if m==3 and (good!=[9,1492,24658,26670,512] or max_depth!=47):
        raise ArithmeticError(('unexpected deterministic counts',good,max_depth))
    print('PASS',m,good,'max depth',max_depth)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run with assertions enabled')
    go()
