"""Exact rational cover for raw monotonicity in the staircase family."""
from fractions import Fraction as F
import sys

M = int(sys.argv[1]) if len(sys.argv)>1 else 7
K = F(sys.argv[2]) if len(sys.argv)>2 else F(24,5)
TARGET = F(sys.argv[3]) if len(sys.argv)>3 else F(99,100)
AMIN, AMAX = F(1,5), F(2)
if not (2 <= M and 0<K<=F(5) and 0<TARGET<1):
    raise ValueError((M,K,TARGET))

def cover():
    count = nodes = rejected = max_depth = 0
    max_upper = F(0)
    stack = [(AMIN,AMAX,F(0),F(1),F(0),AMAX,0)]
    while stack:
        A0,A1,a0,a1,u0,u1,dep = stack.pop()
        nodes += 1
        max_depth = max(dep,max_depth)
        p = a0+u0
        if p >= A1 or a1 == 0 or a0 >= 1:
            rejected += 1
            continue
        a = max(a0,min(a1,A0/M))
        left = max(F(0),A0-a)/(M-1)
        inv = 1/((1-a)*(1-left)**(M-1))
        if inv >= K+1:
            rejected += 1
            continue
        r = (inv-1-A1)/(K+1-inv)
        # The guard above gives p < A1; both lower bounds hold on the box.
        child_lo = max(u0, p-a1*(A1-p))
        if r > 0:
            den = r+child_lo
            pair = max(F(0),(A1*A1-a0*a0-max(F(0),A0-a1)**2/(M-1))/2)
            up = (r+A1)*a1*pair*(1/den**2+u1/(r*den))
            if up < TARGET:
                max_upper = max(max_upper,up)
                count += 1
                continue
        if dep >= 60:
            raise ArithmeticError(("unclosed",tuple(map(str,(A0,A1,a0,a1,u0,u1,r))),str(up) if r>0 else None))
        d = max(range(3),key=lambda j:[(A1-A0)/AMAX,a1-a0,(u1-u0)/AMAX][j])
        edges = [A0,A1,a0,a1,u0,u1]
        lo = edges[:]; hi = edges[:]
        mid = (edges[2*d]+edges[2*d+1])/2
        lo[2*d+1] = mid
        hi[2*d] = mid
        stack += [(*lo,dep+1),(*hi,dep+1)]
    if nodes != 2*(count+rejected)-1:
        raise ArithmeticError("binary cover accounting")
    print(f"PASS k={M+1}, K<={K}: {nodes} nodes, {count} strict terminal boxes, {rejected} empty, depth {max_depth}")
    print("largest terminal bound rounded up (integer millionths):", -(-max_upper*10**6//1))

if __name__ == '__main__':
    cover()
