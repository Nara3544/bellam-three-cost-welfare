"""Integer-coefficient checks for the gain derivative, plus the 12-step counterexample."""
from fractions import Fraction as Q
from math import prod,comb,factorial

# Dictionaries of power coefficients in two variables.
class Poly(dict):
    @staticmethod
    def lift(x):
        return x if isinstance(x,Poly) else Poly({(0,0):x})
    def __add__(self,b):
        h=Poly(self)
        for k,v in self.lift(b).items():h[k]=h.get(k,0)+v
        return h
    __radd__=__add__
    def __neg__(self):
        return Poly({k:-v for k,v in self.items()})
    def __sub__(self,b):
        return self+(-b)
    def __rsub__(self,b):
        return (-self)+b
    def __mul__(self,b):
        h=Poly()
        for (i,j),u in self.items():
            for (s,t),v in self.lift(b).items():
                k=i+s,j+t
                h[k]=h.get(k,0)+u*v
        return h
    __rmul__=__mul__
    def __pow__(self,n):
        assert n>=0
        return prod([self]*n,start=Poly.lift(1))
    def at(self,x,y=0):
        return sum(c*x**i*y**j for (i,j),c in self.items())
X=Poly({(1,0):1});Y=Poly({(0,1):1})

def tile(j,n,k,h):
    # t in [.7k/n,.7(k+1)/n], b in [h/n,(h+1)/n]
    T=7*(k+(k+1)*X);D=10*n*(1+X)
    B=h+(h+1)*Y;E=n*(1+Y)
    H=(D-T)*E+T*B
    c=11 if j==1 else 9
    f=(c*D*E**(j+1)+50*T*B**(j+1))*H**j-100*T*(D-T)*D**(j-1)*B**j*E**(j+1)
    # Direct value check at a rational point in the initial rectangle.
    x=Q(2,7);y=Q(7,3)
    t=T.at(x,y)/D.at(x,y);b=B.at(x,y)/E.at(x,y)
    v=Q(c,50)+t*(b**(j+1)-2*(1-t)*(b/(1-t+t*b))**j)
    assert f.at(x,y)==v*50*D.at(x,y)*E.at(x,y)**(j+1)*H.at(x,y)**j
    return [f.get((u,v),0) for u in range(j+2) for v in range(2*j+2)]

def tiles(n=5):
    for j in (1,2):
        v=[c for k in range(n) for h in range(n) for c in tile(j,n,k,h)]
        print("tile",j,"axis parts",n,"coefficients",len(v),"minimum",min(v))
        assert min(v)>0 and all(isinstance(z,int) for z in v)

def boundary():
    # All increasing in r after denominators are cleared, on the required box.
    # Substitute r=H/J with A in [7/20,11/10].
    a=X;H=a*a*Q(1,2)+a**3*Q(1,6);J=Q(109,25)-a-H
    p=H*J*(J+H)-(Q(3,25)*H*J+Q(9,50)*(H+a*J)*(Q(4,27)*J+Q(1,6)*H))*((1+a)*J+Q(134,25)*H)
    assert max(i for i,j in p if p[i,j])==11
    b=sum(c*(Q(7,20)+Q(11,10)*X)**i*(1+X)**(11-i) for (i,j),c in p.items())
    values=[b.get((i,0),0) for i in range(12)]
    assert min(values)>0
    a=Q(1,2);H=a*a/2+a**3/6;J=Q(109,25)-a-H;r=H/J
    assert p.at(a)==J**3*(r*(1+r)-(Q(3,25)*r+Q(9,50)*(r+a)*(Q(4,27)+r/6))*(1+a+Q(134,25)*r))
    print("PASS cleared endpoint polynomial degree 11 positive coefficients",len(values))
    print("floors after multiplying by 1000:",*[int(1000*t) for t in values])

def logratio(z):
    assert z>=1
    y=(z-1)/(z+1)
    s=sum(2*y**(2*i+1)/(2*i+1) for i in range(64))
    return s,s+2*y**129/(129*(1-y*y))

def example():
    r=Q(17,500)
    a=[Q(1,100)]*11+[Q(1,4)]
    A=sum(a)
    P=prod(1-b for b in a)
    Qend=r+A
    d=(1+r)/P-1-Qend
    assert max(Q(7,20),Q(63,200)+r/2,Q(27,100)+Q(73,100)*r)<A
    assert Q(9,500)<r<Q(41,128) and max(a)<Q(31,100) and sorted(a)==a
    assert logratio(1/P)[1]<min(Q(11,10),A+Q(37,500))
    assert d<Q(109,25)*r
    count=[0]*4
    lower=[0]*4
    scale=10**12
    def walk(n,t,j,w,s,u):
        survival=1
        for i in range(n-1,-1,-1):
            offset=(1-t)*a[i]*survival
            gain=a[i]-offset
            survival*=1-a[i]
            if not gain:continue
            z=r+sum(a[:i])+offset
            lower[j]+=int(scale*w*gain*(s*s+u)/2)
            count[j]+=1
            if j<3:walk(i,offset,j+1,w*gain/z,s+1/z,u+1/(z*z))
    walk(12,Q(1),1,Q(1),Q(0),Q(0))
    assert count==[0,12,55,165] and Q(sum(lower),scale)>Q(611,1000)
    # Integrate (1+A-x)(x^2/2 - x^3/3 + x^4/8)/(r+x)^3.
    f=(1+A-X)*(X**2*Q(1,2)-X**3*Q(1,3)+X**4*Q(1,8))
    shifted=sum(c*(X-r)**i for (i,j),c in f.items())
    def integ(i,c):
        if i==2:
            l,h=logratio(Qend/r)
            return c*(h if c>0 else l)
        return c*(Qend**(i-2)-r**(i-2))/(i-2)
    bound=sum(integ(i,c) for (i,j),c in shifted.items())
    assert bound<Q(603,1000)
    print("PASS E_12 derivative counterexample, depths",*count[1:],"lower numerators",*lower[1:])
    print("PASS scaled by 10^12: discrete lower",sum(lower),"continuum upper",int(scale*bound)+1)
if __name__=='__main__':
    if not __debug__:raise ValueError("assertions required")
    tiles()
    boundary()
    example()

