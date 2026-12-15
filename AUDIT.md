# Independent audit: three-cost bilateral trade (Bellam, Conjecture 8)

Checked 2026-12-15, UTC; companion to the proof. Source: https://arxiv.org/html/2612.03036v2#A2 (Bellam, version 2, §§2 and B). This is a mathematical and computational cross-check. It does not assert peer review or full Lean formalization.

## Scope and verdict

The target is the infimum over seller/buyer distributions of the supremum over deterministic reserves of expected welfare divided by expected first-best welfare. Welfare counts the valuation of the final owner. Values and costs are independent, nonnegative and have finite expectations. This is not trade probability, gains from trade, or a profit ratio. In the proof the sharp answer is the infimum of ratios in the explicit three-point family in Appendix B, not a decimal treated as an exact real number. I see no outstanding mathematical gap in the submitted v1 reduction after checking both directions, signs, support and endpoints. Below are additional justifications and an independent standard-library-only checker.

## 1. Exact upper bound, including arbitrary tie-breaking

For 0<w<c<1<H, put A=(H−1)/(H−w), B=(H−1)/(H−c). The seller has probabilities A, B−A, 1−B on 0,c,1. Let m=(B−A)c+1−B and U₁=(B−A)(H−c), U₂=(1−B)(H−1). Independently, assign the buyer unnormalized masses b_w=U₁/(Aw), b_c=U₂/(Ac), 1 to w,c,H. Multiplying all expectations by the common normalization factor leaves the welfare ratio unchanged. The unnormalized first best is D=H+b_w(m+Aw)+b_c(m+Ac).

For bids at w, c and 1, the H-buyer's profits are equal. With adversarial ties, a reserve R≤w causes loss at least U₁+U₂ from H alone; w<R≤c costs b_w Aw+U₂; R>c costs b_w Aw+b_c Ac or more. All three displayed losses equal U₁+U₂. At R=0 equality holds, so the exact best fraction for this instance equals 1−(U₁+U₂)/D under the paper's tie convention. At equality R=w or R=c the lower types may themselves be indifferent; no step requires them to trade then.

For any tie rule, keep the weights and seller unchanged, and lower only H to H−ε with 0<ε<H−1. For R≤w,
 A(H−ε−R) ≥ A(H−ε−w) > B(H−ε−c) > H−ε−1,
so only the zero-cost seller trades with the highest buyer. For w<R≤c the bid at c strictly beats 1 and no bid above c can do better than c. A bid below c may win; this only increases lost trade. The H-type loss here is at least U₂−(1−B)ε. For R>c both lower buyers are excluded. Consequently every reserve suffers loss at least U₁+U₂−(1−A)ε, while the first best becomes D−ε. This bound is uniform even when the reserve varies with ε. Taking ε↓0, then the infimum over w,c,H, proves the same upper bound for every rule. There is no need to exchange pointwise and uniform limits.

Define p=1−A/B, q=1−B, x=w/H; a=1−p, b=1−q, d=c/H. Then d=p+ax, 1/H=q+bd, and conversely the full open cube p,q,x∈(0,1) gives admissible instances. With t=1−x, M₀=m/H=bd(p+q)+q²,
 (U₁+U₂)/(D−U₁−U₂) = abtxd(p+q)/[xd+M₀t(pd+qx)].
Thus r=(1−ρ₃)/ρ₃ is the supremum of these ratios. Positivity and finiteness are automatic: the denominator before normalizing is at least H and U₁+U₂<H, so 0<r≤1. In particular not just a numerical optimizer but each point supplies a valid lower bound on r.

## 2. Lower bound: supporting details for sign and endpoint checks

Translation by the smallest seller cost k followed by rescaling to maximum cost 1 is legitimate: transform buyer values to max(v−k,0) and lift any normalized reserve by adding k after undoing scaling. For v<k no gains are attainable, while the positive denominator in original units adds k to both benchmark and achieved welfare. For v=k the only possible trade is welfare-neutral. For v>k the translated profits and gains scale homogeneously and the worst-case tie bound lifts to every tie rule. Two- or one-point sellers are not singular substitutions into formulas: the known two-cost result applies, or the same bound follows by the one-term argument and ordinary two-cost substitution; one cost is efficient.

For the normalized three-positive-probability law the constructed N in the source is continuous on (0,1] and at zero when N(0)=0: the lower formula is zero to the right of zero because m>0; the expression defining the running maximum on [c,1] is continuous, its denominator ≥Ac>0, and at c its value is ≤N(c). Hence there is no CDF endpoint ambiguity. One may take the continuous measure with masses μ([0,x))=N(x) for 0≤x≤1 and add 1−N(1) at 1. For y∈(0,c], expected loss is Ay[1−N(y)]. For c<y≤1 it is
 [By−(B−A)c][1−N(y)] +(B−A)(y−c)N(g(y)).
Both bounds follow directly from N's definition, including the atom at 1 when y=1 and the buyer may stay out. For v>1, the same finite-bid classification gives (9) or (10); at v=h ties must use (9), because a bid at c ties the bid at 1. No shading loss occurs at reserve 1 for v>1. Integrating against the independent buyer law (nonnegative measurable losses) yields a deterministic reserve via averaging. This avoids relying on a continuum minimax theorem or compactness of discontinuous payoffs.

The v1 one-term lemma uses M≥bpd. Its intermediate inequality is valid because b/(x+Mpt)≤1/(x+p²dt) is equivalent to bx+bp²dt≤x+Mpt, which follows termwise. The strengthened factor b is needed only when V≤1, in which case M≥pd. The transformed target to ensure N(1)≤1 is exactly U n(g(V))≤r(m+Dᵥ), with U=(B−A)(V−c) and n=N/ρ. Here m+Dᵥ=q+bV, so the bound bVr suffices.

In (9), c≤u≤g₂(v) means d=c/v≤s=u/v<1 and z=1/v≥q+bs. Decreasing z to q+bs leaves all denominators and signs of X,Y fixed but increases the positive parts and bracket, and increases Q; if the old bracket is nonpositive the one-term lemma already suffices. Thus one must reclassify the active branches after changing z. For Y≥X>0 and n(g(v))>0, the n(g(u)) branch is also positive. The redundant branch can be removed, but the v1 program also verifies it. In this active case d=p+ax and s=d+aty imply X=abx, Y=abH, D=abG, T=abpty, with G,H as in v1. The identity H+pty=d verifies the cost term 1+T/Y=d/H; D+T=abK verifies the revenue factor 1+T/D=K/G. Consequently the normalized ratio is exactly C/E. For y=0 it reduces to C₀/E₀. For y>0, p,q,x in the open cube, comparing C/E with C₀/E₀ uses positive cross factors. H≥x>0 and G>0; the endpoint x=0 never enters the active branch. On the closed cube a polynomial certificate is stronger than required and evaluates no singular ratios.

If only n(g(u)) is positive, write s=y, d=y(p+ax), allowing x=1 at d=s. Then Y=abyx, D=aby(1+pt), T=abpty. The identities D+T=aby(1+2pt) and Y+T=aby(x+pt) yield C₂/E₂. When neither is active, D≤bs and M≥q(q+bs) imply C₄/E₄ by separate monotonicity. All denominator tests remain strict on the actual domain and ties in positive parts are included in the inactive case. For (10), if w=v−(v−1)/A>0 then 0<w<c'=g₂(v)<c<1, h'=v, and g'(v)=w. The new m is smaller; n'(c')≥n'(w)≥n(w). Each nonnegative term in (10) is dominated by the corresponding term of the new (9).

## 3. Independent exact computation

For a polynomial P of coordinatewise degrees n_i on the closed cube, homogenize using z_i/(1+z_i) in place of x_i, and multiply by ∏(1+z_i)^{n_i}. Nonnegative coefficients prove P≥0 on the cube by continuity. If some coefficients are negative, split one coordinate. For the left half use z→z/(2+z) and multiply by (2+z)^n; for the right half use z→1+2z. This is mathematically equivalent to a Bernstein test, implemented with independent sparse integer polynomials, no matrix routines, NumPy, SymPy or stored coefficients. The comparison test retains the extra positive common factor abtx rather than cancelling it. Dividing by qy is checked by examining exponents after symbolic expansion. The two half-cubes cover the parent, and the total certified volume is reported independently as an exact fraction.

Results: the joint tests (main and redundant) passed respectively in 52 and 37 leaves, depths 19 and 15. Single tests (second active, one term, neither active) passed in 53, 7, 7 leaves, depths 10, 5, 5. Each test had total volume exactly 1. The exact upper-family script checks both the source witness and the v1 rational witness. Run normally without optimization, since assertions are used.

```python
"""Independent exact checker for k=3: standard-library only; no Bernstein routines."""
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
    def divide_qy(self):
        assert all(j[1]>=1 and j[3]>=1 for j in self)
        return P(((i,j-1,k,l-1),a) for (i,j,k,l),a in self.items())
def var(i):return P({tuple(int(i==j) for j in indices):1})
p,q,x,y=map(var,indices)
a=1-p; b=1-q; t=1-x; d=x+p*t; s=d+(1-d)*y
U=d+t*y; V=d-p*t*y; Z=U+p*t*y
m0=b*p*d+q*(q+b*d); m=b*p*d+q*(q+b*s)
c0=b*(1-d)*x*d*(p+q)
e0=d*x+m0*t*(p*d+q*x)
c=b*(1-d)*x*V*(p*U+q*(1-y)*Z)
e=x*U*V+m*t*(p*U*V+q*(1-y)*x*d)
# Compare using cross products, WITHOUT dividing out abt x.
c1=b*(1-d)*x*U*(p+q*(1-y))
e1=x*U+m*t*(p*U+q*(1-y)*x)
c2=b*q*(1-y)*a*y*x*(1+2*p*t)
e2=a*y*x*(1+p*t)+(b*p*y*d+q*(q+b*y))*q*(1-y)*d
c3=p*(1-d)*x; e3=x+p*p*d*t
c4=b*q*(1-y)*y; e4=y+q*q*(q+b*y)*(1-y)
def easy(c,e): return 17697*e-100000*c
def hard(c,e): return (c0*e-e0*c).divide_qy()
def bound(c,e): return [easy(c,e),hard(c,e)]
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
        assert k<48
        i=order[k%len(order)]
        for kind in ['L','R']:
            rec([(axis_trans(A,i,d[i],kind),d) for (A,d) in arr],k+1)
    rec(list(map(pos,F)),0)
    print("certified leaves/depth/volume", sum(counts.values()),max(k for k,j in counts),sum(Fraction(v,2**k) for (k,j),v in counts.items()))
assert __debug__
for F,order in [(bound(c,e),[0,1,2,3]),(bound(c1,e1),[0,1,2,3]),([easy(c2,e2)],indices),([easy(c3,e3)],[0,2]),([easy(c4,e4)],[1,3])]:
    check(F,order)
from fractions import Fraction as F
def upper(A,B,c):
    H=(1-B*c)/(1-B)
    w=H-(H-c)*B/A
    assert 0<w<c<1<H and (H-w)*A==(H-c)*B==H-1
    m=(B-A)*c+(1-B)
    U1=(B-A)*(H-c)
    U2=(1-B)*(H-1)
    bw=U1/(A*w); bc=U2/(A*c)
    assert U1+U2==bw*A*w+U2==bw*A*w+bc*A*c
    D=H+bw*(m+A*w)+bc*(m+A*c)
    r=(U1+U2)/(D-U1-U2)
    p=1-A/B; q=1-B; a=A/B; b=B; x=w/H; d=c/H; t=1-x
    C0=a*b*t*x*d*(p+q); E0=x*d+(b*d*(p+q)+q*q)*t*(p*d+q*x)
    assert r==C0/E0
    print("H,w,bw,bc",H,w,bw,bc)
    print("r, rho",r,1/(1+r))
    assert r>F(17697,100000) and 1/(1+r)<F(849634,1000000)
    return r
upper(F(636958,10**6),F(773884,10**6),F(632928,10**6))
p,q,x = F(177,1000),F(226,1000),F(126,1000)
b=1-q; a=1-p; d=p+a*x
upper(a*b,b,d/(q+b*d))
```
