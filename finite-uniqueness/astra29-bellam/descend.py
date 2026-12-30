"""A small-m reference implementation of global/DESCENT.md, section 6.

Arithmetic is generic (fractions.Fraction or float).  The binary recursion is
exponential.  The printed float iterations are illustrations, not certificates.
Example: python3 -B descend.py .3 0 .1 0 .17 0
"""
import argparse
from math import isfinite

def valid(z):
    return z[0]>0 and all(0<=v<1 for v in z[1:]) and any(z[1:])

def objective(z, derivative=True):
    """Return f, or (f, gradient of log(f)) in r,a coordinates."""
    if not valid(z):raise ValueError('r>0, 0<=a_i<1, sum a_i>0 required')
    n=len(z)-1
    q=[z[0]];p=1
    for v in z[1:]:
        q.append(q[-1]+v)
        p=p*(1-v)
    C=(1+z[0])/p
    d=C-1-q[-1]
    # W_m(1)=K*G-d*h. For rational inputs, use a rational 1 even at the root.
    one=1+z[0]*0
    def pair(i,t):
        if not i:return 0,1
        a=z[i]
        if not a:return pair(i-1,t)
        x=a*(1-t)
        c=a*t/(q[i-1]+x)
        L,h=pair(i-1,t+x)
        R,H=pair(i-1,x) if c else (0,0)
        return L+a*t+c*R,h+c*H
    G,h=pair(n,one)
    numerator=C+d*(h-1)
    K=numerator/G
    if not derivative:return K
    # Hold K,d fixed. On each branch compute W and dW/dt locally,
    # accumulating the direct a_i and q_{i-1} derivatives with path weights.
    da=[0]*(n+1);dq=[0]*(n+1)
    def row(i,t,w):
        if not i:return -d,0
        a=z[i];s=1-t
        x=a*s
        den=q[i-1]+x
        c=a*t/den
        L,Lt=row(i-1,t+x,w)
        # The contribution from R is needed even at c=0.
        R,Rt=row(i-1,x,w*c)
        da[i]+=w*(s*(Lt+c*Rt)+t*K+(t-c*s)*R/den)
        dq[i-1]-=w*c*R/den
        return L+a*t*K+c*R,(1-a)*Lt-a*c*Rt+a*K+a*(1+c)*R/den
    row(n,one,one)
    for i in range(n-1,-1,-1):dq[i]+=dq[i+1]
    dgrad=[1/p-1]+[C/(1-a)-1 for a in z[1:]]
    return K,[(1+v*h-u-b)/numerator for v,u,b in zip(dgrad,da,dq)]

def field(z,g):
    return [-z[0]**2*g[0]]+[-(a if v>=0 else 1-a)**2*v for a,v in zip(z[1:],g[1:])]

def step(z,pair=None):
    """Return z_new, f_new, eta, sigma_squared_at_z, using backtracking."""
    f,g=objective(z) if pair is None else pair
    v=field(z,g)
    s2=-sum(x*y for x,y in zip(g,v))
    h=z[0]*0+1
    while True:
        u=[x+h*y for x,y in zip(z,v)]
        if valid(u) and all(a==0 or b>0 for a,b in zip(z,u)):
            F=objective(u,False)
            if F<=f*(1-h*s2/2):return u,F,h,s2
        h=h/2
        if not h:raise ArithmeticError('step size underflow')

def solve(z,limit=10000,tol=1e-7):
    """Floating-point demonstration. Return the current point and diagnostic."""
    if not all(isfinite(v) for v in z):raise ValueError('nonfinite coordinate')
    z=[float(x) for x in z]
    for i in range(limit+1):
        f,g=objective(z)
        v=field(z,g)
        s2=-sum(x*y for x,y in zip(g,v))
        if not isfinite(f) or not isfinite(s2):raise ArithmeticError('nonfinite value')
        if s2<=tol**2:return z,f,i,s2,'tolerance'
        if i==limit:break
        u,F,h,_=step(z,(f,g))
        if u==z:return z,f,i,s2,'roundoff'
        z=u
    return z,f,i,s2,'limit'

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('z',nargs='*',type=float,default=[.3,0,.1,0,.17,0],help='r a1 ... am')
    parser.add_argument('--limit',type=int,default=10000)
    parser.add_argument('--tol',type=float,default=1e-7)
    args=parser.parse_args()
    if args.limit<0 or args.tol<=0:parser.error('bad limit or tolerance')
    if len(args.z)>20:parser.error('direct recursion is intended for small m only')
    z,f,i,s2,status=solve(args.z,args.limit,args.tol)
    print('illustration only, binary64;',status,'after',i,'steps')
    print('K',format(f,'.14g'),'gamma',format(f/(1+f),'.14g'),'sigma',format(s2**.5,'.6g'))
    print('r and a:',*(format(x,'.10g') for x in z))
