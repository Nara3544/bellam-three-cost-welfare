"""Independent exact check using critical widths instead of residual margins."""
from fractions import Fraction as F

def replay():
    k=F(204903,45097)
    delta=F(231,50)-k
    cap=F(1,4500)
    edges=[F(n,512) for n in range(177,404)]
    if (edges[0],edges[-1]) != (F(177,512),F(403,512)) or len(edges)!=227:
        raise ArithmeticError("Incomplete A coverage")
    widths=[]
    margins=[]
    for a,b in zip(edges,edges[1:]):
        if b-a != F(1,512) or not 0<cap<a<b<1:
            raise ArithmeticError("Invalid or noncontiguous slab")
        z=(1-a/7)**7
        activ=(k+1)*z-1
        if activ<=0:
            raise ArithmeticError(("Activation test denominator",a,b))
        r=max(F(19,1000),(1-(1+b)*z)/activ)
        T=(1+b/7)**7
        # From Cauchy's inequality and the prefix estimate; this bound
        # is no greater than T-1 by the binomial expansion of T.
        G=b*(1+3*b/14)
        if not 0<G<=T-1:
            raise ArithmeticError(("Incompatible gain envelopes",a,b))
        # Multiply all derivative terms by r before rearranging to the
        # critical width.  This is an exact cross multiplication.
        transport=k*(T*(r+b*b/2)+G)
        budget=r*delta+transport
        head=r*delta*a
        critical=head/budget
        if not cap<critical:
            raise ArithmeticError(("Unclosed slab",a,b,critical))
        widths.append((critical,a,b))
        margins.append(((head-cap*budget)/r,a,b))
    ml,aa,bb=min(margins)
    sl,la,lb=min(widths)
    if ml<=F(61,100000):
        raise ArithmeticError(("Insufficient uniform margin",ml))
    print(f"PASS {len(margins)} contiguous slabs, minimum residual margin > 61/100000 at [{aa}, {bb}]")
    print(f"Minimum critical width > 1/4500 at [{la}, {lb}]")
if __name__=="__main__":
    replay()
