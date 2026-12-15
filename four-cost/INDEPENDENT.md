# A strict separation of the four-cost benchmark in Bellam's Conjecture 8

**Computer-assisted result, independently replayed; not peer-reviewed.** Let γ₄ denote the true guarantee over all independent buyers and four-cost sellers in the model of [Bellam, v2, §§2 and B](https://arxiv.org/html/2612.03036v2#A2). Let ρ₄ denote the infimum of the family explicitly described at the beginning of Appendix B: seller costs (0,c,d,1), buyer values (w,c,d,H), 0<w<c<d<1<H, cumulative seller probabilities
 F₁=(H−1)/(H−w), F₂=(H−1)/(H−c), F₃=(H−1)/(H−d), F₄=1.
We prove, even allowing **arbitrary buyer probabilities on these four values** in the restricted family,
 γ₄ ≤ 4778825234814511301338273/5702914156402129919923873 < 419/500 ≤ ρ₄.
Thus the proposed family is not extremal at k=4. No numerical estimate of an optimum is used. This does not determine γ₄ or address the special case k=3. The four-point family is also the one implemented in [the paper’s ancillary program](https://arxiv.org/src/2612.03036v2/anc/conjecture/family.py), but no numerical tolerances or optimizer are used here. If a different benchmark is later defined, the precise family statement above controls the scope.

## 1. An unrestricted buyer with five values

Use the same seller form. Let f_i=F_i−F_{i−1}, F₀=0, C_i the corresponding seller cost, m=∑ f_i C_i, E(v)=∑ f_i(v−C_i)⁺ and U_i=f_i(H−C_i). Define
 t=d−(d−c)F₂/F₁,    V=(w,t,c,d,H).
Then w<t<c: the affine function y↦y−(y−c)F₂/F₁ is strictly decreasing and equals c at c and w at H. Assign unnormalized masses
 b_H=1, b_d=U₄/E(d), b_c=U₃/E(c), b_w=U₂/E(w), b_t=b_d f₂(d−c)/E(t).
All are strictly positive. Under adverse ties, for reserve R≤1 the loss of H is
 U₂·1_{R≤w}+U₃·1_{R≤c}+U₄·1_{R≤d};
for 1<R<H it is zero, and for R≥H adverse shutdown adds E(H). Indeed at H bidding w,c,d,1 gives identical profit, while below w a still lower bid is better. The loss of d is f₂(d−c)·1_{R≤t}+E(d)·1_{R≥d}. Each lower type z∈{w,t,c} loses E(z)·1_{R≥z}. Each shading loss is paired with the same weighted shutdown loss at the corresponding threshold. Thus the total unnormalized loss is at least
 K=U₂+U₃+U₄+b_d f₂(d−c)
for every reserve and equals K at R=0. The unnormalized first best is W=H+K+m(b_w+b_t+b_c+b_d), so the best welfare fraction equals 1−K/W.

At w=1/4, c=12/25, d=3/4, H=20/9 this gives
 t=2787/6272, F=(44/71,275/392,44/53,1),
 b=(23/25,69134688/2021818931,15975/25088,2783200/6529017,1).
Direct substitution yields the rational fraction in the theorem. The first verifier below independently checks all reserve regimes via exact rational profit comparisons, including the six breakpoints and five intervening open intervals. Larger reserves are dominated by 1.

For other tie rules, lower every buyer value by η>0 smaller than w, keeping probabilities fixed. At any fixed reserve, every maximizing action at the lowered value has acceptance probability no greater than every maximizing action at the original value: add the two optimality inequalities for their affine profits. Since acceptance sets are nested prefixes, loss cannot fall by more than η per normalized buyer compared with the old adverse loss, uniformly even across reserve thresholds. The first best cannot increase. Hence in the limit the same upper bound holds for the infimum under every tie rule.

## 2. Lower bound on the four-value family, without specifying buyer weights

Scale all values, costs, reserves and bids by 1/H so the top buyer now equals 1. Let
 a=1−F₁/F₂, b=1−F₂/F₃, g=1−F₃, x=1−w/H,
 p=(1−a)(1−b)(1−g)=F₁,  S=a+b+g,
 A=1−x,   C=A+ax,   D=C+bx.
The rescaled buyer values are A=w/H, C=c/H, d/H=1−(1−a)(1−b)x, and 1. Let M=1−p−pxS be the rescaled seller mean. In these units
 E(A)=pA,  E(C)=pC,  E(d/H)=pD.
To verify the identities, seller masses above zero contribute f_i(1−C_i/H)=px times a,b,g respectively, so 1−M=p+pxS. The shading loss f₂(d−c)/H=pabx since d/H−C=(1−a)bx. Thus E(d/H)=p(d/H)+pabx=pD.

Fix ρ=419/500, λ=81/500, r=λ/ρ=81/419. Define
 n_w=(1−rM/(pA))⁺,    n_c=(1−rM/(pC))⁺,
 ψ=1−rM/(pD)+(abx/D)n_w,    n_d=max(n_c,ψ).
In the original units, take four reserves
 0,    (t+c)/2,    (c+d)/2,    1
with probabilities
 ρ n_w,    ρ(n_c−n_w),    ρ(n_d−n_c),    1−ρ n_d.
The first three are nonnegative because A<C and n_d≥n_c. We verify n_d≤1+r=1/ρ separately below.

By the loss formulas of §1, w and c have expected loss at most λ times their first best directly from the definitions of n_w,n_c. In normalized units the expected loss of d is pD(1−ρ n_d)+pabx·ρ n_w because the second reserve is above t. This is at most λ(M+pD) by n_d≥ψ. For the top buyer, the expected normalized loss is
 ρ px(a n_w+b n_c+g n_d).
It remains to check
 px(a n_w+b n_c+g n_d)≤r,              n_d≤1+r.                         (∗)
These bounds are pointwise in the four buyer types and under adverse ties. Averaging over any buyer weights on those types implies that some deterministic reserve attains welfare at least ρ times first best. The same lower bound holds for every other tie rule.

## 3. Six polynomial inequalities suffice

All parameters a,b,g,x lie strictly in (0,1), and A,C,D,p are positive. Multipliers used to clear denominators below are therefore positive. Let L=ACD,
 J₁=axC(D+bgx),  J₂=bxAD,  J₃=gxAC.
The following six polynomials are each nonnegative on the **entire closed unit cube**, not merely where the associated branch is active. They result from multiplying (∗) by the stated factors:

1. n_d=n_c, n_w>0 (so n_c>0), multiply the high slack by 419 AC:
 (81−419pxS)AC+81Mx[aC+(b+g)A].
2. n_d=n_c, n_w=0, n_c>0, multiply by 419 C:
 (81−419px(b+g))C+81Mx(b+g).
 If n_c=0 on this branch, the high loss is zero.
3. n_d=ψ, n_w>0 (so n_c>0), multiply by 419 ACD:
 81[L+M(J₁+J₂+J₃)]−419px[SL+abJ₃].
4. n_d=ψ, n_w=0, n_c>0, multiply by 419 CD:
 (81−419px(b+g))CD+81Mx(bD+gC).
5. n_d=ψ, n_w=n_c=0, multiply by 419 D:
 (81−419pxg)D+81Mxg.
6. To check 1+r−ψ when n_w>0, multiply by 419 pAD:
 81(M+pD)A−419pabxA+81Mabx.
 If n_w=0, then ψ≤1; also n_c≤1, so the remaining normalization tests are automatic.

For clarity, when n_w>0, ψ=1+abx/D−(rM/pD)(1+abx/A). In case 3 the coefficient of rM/p in the high loss bracket is a/A+b/C+g/D+abgx/(AD). This yields J₁+J₂+J₃ after multiplication by xACD. All ties in a max or positive part are covered.

### Exact finite verification

For a polynomial of coordinate degrees n_i on a box already identified with the unit cube, substitute y_i=z_i/(1+z_i) and multiply by ∏(1+z_i)^{n_i}. Nonnegative coefficients imply nonnegativity throughout the closed box by continuity. When coefficients have mixed signs bisect one coordinate. For the left half substitute z→z/(2+z) and multiply by (2+z)^n, and for the right half substitute z→1+2z. Both represent the corresponding half-box with a positive scale. In the integer implementation a monomial z^d contributes binom(n−d,j−d)2^(n−j) to power j≥d on the left, or binom(d,j)2^j to j≤d on the right. Coordinates cycle in order a,b,g,x. The six checks terminate with leaf counts (58,19,127,18,10,2), depths (12,11,20,11,8,1), certified volume exactly 1 each. No floating-point computation is used.

### Verifier A: rational unrestricted witness

```python
"""Rational upper witness, with full univariate reserve partition."""
from fractions import Fraction as Q
if not __debug__:raise RuntimeError("Run without -O.")
w,c,d,H=Q(1,4),Q(12,25),Q(3,4),Q(20,9)

assert 0<w<c<d<1<H
C=[Q(0),c,d,Q(1)]
V=[w,c,d,H]
F=[(H-1)/(H-z) for z in [w,c,d,1]]
f=[F[0]]+[F[i]-F[i-1] for i in [1,2,3]]
assert all(a>0 for a in f) and sum(f)==1
m=sum(a*t for a,t in zip(f,C))
G=[[a*max(v-t,0) for a,t in zip(f,C)] for v in V]
E=[sum(row) for row in G]
b=[Q(0),Q(0),Q(0),Q(1)]
for i in range(2,-1,-1):
    b[i]=sum(b[j]*G[j][i+1] for j in range(i+1,4))/E[i]
assert all(a>0 for a in b)

t=d-(d-c)*F[1]/F[0]
assert w<t<c
b[0]-=b[2]*G[2][1]/(F[0]*w)
b.insert(1,b[2]*G[2][1]/(F[0]*t))
V.insert(1,t)
G=[[a*max(v-z,0) for a,z in zip(f,C)] for v in V]
E=[sum(row) for row in G]
W=sum(a*(m+e) for a,e in zip(b,E))
K=sum(b[i]*E[i] for i in range(4))
# The objective achieved by each reserve is piecewise constant in R. In any
# interval [C[j],C[j+1]), the only moving profit is (v-R)*F[j]. Its ties
# with opt-out or eligible cost bids are at v or the listed crossings.
cuts=set(C)
for v in V:
    if 0<=v<=1:cuts.add(v)
    for j in range(3):
        for i in range(j+1,4):
            r=v-(v-C[i])*F[i]/F[j]
            if C[j]<=r<=C[j+1]:cuts.add(r)
cuts=sorted(cuts)
tests=cuts+[(x+y)/2 for x,y in zip(cuts,cuts[1:])]
def loss(R,v,row):
    # (profit, loss), max prioritizes profit then adverse loss.
    opts=[(Q(0),sum(row))]
    for p in set([R]+[z for z in C if z>=R]):
        ac=sum(a for a,t in zip(f,C) if t<=p)
        opts.append(((v-p)*ac,sum(g for g,t in zip(row,C) if t>p)))
    return max(opts)[1]
values=[sum(a*loss(R,v,row) for a,v,row in zip(b,V,G)) for R in tests]
assert t==Q(2787,6272)
assert F==[Q(44,71),Q(275,392),Q(44,53),Q(1)]
assert b==[Q(23,25),Q(69134688,2021818931),Q(15975,25088),Q(2783200,6529017),1]
assert cuts==[0,w,t,c,d,1] and min(values)==K
assert all(v==K for v in values[len(cuts):])
rho=1-K/W

assert rho==Q(4778825234814511301338273,5702914156402129919923873)<Q(419,500)
print("Verified best welfare / first-best =",rho,"< 419/500")

```

### Verifier B: arbitrary weights on the restricted family

```python
"""Independent exact checker for k=4: standard-library only; no Bernstein routines."""
from math import comb
from collections import defaultdict
from fractions import Fraction
indices=range(4)
zero=(0,)*4
class P(dict):
    def __add__(self,r):
        if type(r)==int:r=P({zero:r})
        ret=P(self)
        for i,a in r.items():
            ret[i]=ret.get(i,0)+a
            if not ret[i]: del ret[i]
        return ret
    __radd__=__add__
    def __neg__(self):
        return P((i,-a) for i,a in self.items())
    def __sub__(self,r):
        return self+(-r)
    def __rsub__(self,r):
        return -self+r
    def __mul__(self,r):
        if type(r)==int:r=P({zero:r})
        ret=P()
        for i,a in self.items():
            for j,b in r.items():
                k=tuple(x+y for x,y in zip(i,j))
                ret[k]=ret.get(k,0)+a*b
                if not ret[k]: del ret[k]
        return ret
    __rmul__=__mul__
def var(i):return P({tuple(int(i==j) for j in indices):1})

a,b,g,x=map(var,indices)
p=(1-a)*(1-b)*(1-g)
c=1-(1-a)*x
D=1-x+(a+b)*x
m=1-p-p*x*(a+b+g)
L=(1-x)*c*D
m1=a*x*c*(D+b*g*x)
m2=b*x*(1-x)*D
m3=g*x*(1-x)*c
gain=p*x*((a+b+g)*L+a*b*m3)
retained=L+m*(m1+m2+m3)
poly=81*retained-419*gain
def axis_trans(A,i,deg,kind):
    # x=z/(1+z), or restrict existing homogeneous polynomial to half-box.
    new=defaultdict(int)
    for w,v in A.items():
        d=w[i]
        for j in (range(d+1) if kind=='R' else range(d,deg+1)):
            if kind=='R': C=comb(d,j)*(2**j)
            elif kind=='L': C=comb(deg-d,j-d)*(2**(deg-j))
            else:C=comb(deg-d,j-d)
            new[w[:i]+(j,)+w[i+1:]]+=v*C
    return {w:v for w,v in new.items() if v}
def pos(P):
    deg=tuple(max(k[i] for k in P) for i in indices)
    for i in indices:P=axis_trans(P,i,deg[i],'init')
    return (P,deg)
def check(F,order):
    counts=defaultdict(int)
    def rec(arr,k):
        for j,(A,d) in enumerate(arr):
            if all(v>=0 for v in A.values()):
                counts[k,j]+=1
                return
        assert k<180
        i=order[k%len(order)]
        for kind in ['L','R']:
            rec([(axis_trans(A,i,d[i],kind),d) for (A,d) in arr],k+1)
    rec(list(map(pos,F)),0)
    volume=sum(Fraction(v,2**k) for (k,j),v in counts.items())
    assert volume==1
    print("certified leaves/depth/volume",sum(counts.values()),max(k for k,j in counts),volume)


if not __debug__:raise RuntimeError('Run without -O')

A=1-x;S=a+b+g
# scaled n=N/ρ; r=λ/ρ=81/419. n_w=(1-rm/(pA))+, n_c=(1-rm/(pc))+
# n_d=max(n_c,1-rm/(pD)+(abx/D)n_w)
# need p x[a n_w + b n_c+g n_d] ≤r, and n_d≤1+r
def inspect(label,poly):
 print(label,pos(poly)[1]);check([poly],indices)
# n_d=n_c
inspect("nw+,nd=nc",(81-419*p*x*S)*A*c+81*m*x*(a*c+(b+g)*A))
inspect("nw-,nd=nc",(81-419*p*x*(b+g))*c+81*m*x*(b+g))
# n_d=psi and nw+
inspect("nw+,nd=psi",poly)
# n_d=psi and nw-, nc+
inspect("nw-,nc+,nd=psi",(81-419*p*x*(b+g))*c*D+81*m*x*(b*D+g*c))
# n_d=psi and nw-, nc-
inspect("nw-,nc-,nd=psi",(81-419*p*x*g)*D+81*m*x*g)
# n_d≤1+r if nw+
inspect("nd≤1+r",81*(m+p*D)*A-419*p*a*b*x*A+81*m*a*b*x)

```

