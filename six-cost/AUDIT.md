# Independent audit: k=6 ordered localization and diagonal bridge

**Scope.** Audit of the uploaded candidate v1 mathematics and exact checkers only; not evaluation of a stationary point, uniqueness, or a high-precision interval. The K⁺ in the ordered proof is 236953/50000=4.73906. The accompanying k=5 guarantee and canonical test are dependencies, not new conclusions of this audit.

## Ordered reduction

With the seller minimum zero and high value 1, q=f₀=P₅, F_i=q/P_i, f_i=q a_i/P_i. The high profit at cost i is qY_i. All active, no bypass implies s=1−Y₁>0 (otherwise the first threshold is 0 or bypassed), nonincreasing Y_i, and U_i=1−P_{i−1}Y_i. Equal profits are handled by the earliest maximizer, so equality of adjacent Y's causes no extra branch. On each step ending at c_i the normalized gain e(v)=E(v)/q has slope 1/P_{i−1}, and e(U_i)=D_i, e(c_i)=Z_i. In particular D_{i+1}−Z_i=Y_i−Y_{i+1}≥0 and every D_i≥s>0. Activity of s implies Ks>d because the scaled raw prefix through c₁ is K−d/v.

I independently recomputed the forced-posting state. If e(v)h(v)=K⁺e(v)+Σ f_j(v−c_j)⁺h(c_j)/q−d with zero cost omitted in the sum, then on [c_j,c_{j+1}] write h(v)=K⁺+A_j−L_j/e(v). The slope ratio after the jump is A_j=(1−a_j)A_{j−1}+a_j h(c_j). Continuity gives L_j=L_{j−1}+Z_j(A_j−A_{j−1}); substitution gives the manuscript recurrence, including the **unchanged** L_j=(1−a_j)L_{j−1}+a_j K⁺ Z_j>0. Thus h is strictly increasing. Actual n(v) is bounded by max(0,h(v)) inductively: h(c_i)>0 since h(s)>0, and n(θ_i(v))≤n(c_i)≤h(c_i); take the nonnegative running maximum only after comparing the raw recursion. At requested thresholds h>0. This ordering avoids any invalid global assertion that an unclipped function can dominate a positive part where negative.

Increasing A_j's increment by replacing Z_j with D_{j+1} in its negative summand, without changing L, is safe. Direct expansion of the resulting upper score yields
$$
 t[1-\overline S]
 =t-q k'\sum_i W_i(1+\sum_{j<i}a_j)
 +\sum_{i=1}^5\frac{t q W_iL_{i-1}}{D_i}
 +\sum_{i=2}^5\frac{t q a_{i-1} L_{i-2}\sum_{l\ge i}W_l}{D_i}.
$$
Here $k'=236953$, $t=50000$. Code uses $t q L_0=tM$ and updates exactly; iterating $H\leftarrow H D_i+E N_i,\ E\leftarrow E D_i$ clears the denominators correctly. Independently evaluating the direct score and the generated polynomial on 16 pseudorandom assignments modulo $2^{61}-1$ also matched; this is a consistency check, not the sign proof.

## Numeric soundness and replay

The degree vector (7,6,5,4,3,6,5,5,4,3) gives 33,868,800 entries. The product of the largest binomial divisors over the axes is 4,536,000,000, safely within signed 64 bits. Every dense matrix product is preceded by the Python-integer bound max|X|×max row sum <2^63, which bounds intermediate sums as well because the basis matrix is nonnegative. The initial bound excludes the signed minimum, so abs never encounters −2^63. Truncation with quotient and nonnegative remainder produces floor(uX/d); the first product has absolute value at most 2^60 including for negative X (u uses a +1 divisor guard). The remainder product is at most 2^61. Hence no fixed-width overflow can occur. The ratio splits only average pairs downward; C++ input is also explicitly checked within ±2^61. Pair sums and negative-minimum heuristics then fit.

The stream axis order (R₁,R₂,R₃,R₄,a₁,…,a₅,s) matches 720 six-dimensional C-contiguous tensors per block and the six switch strides 5880,840,140,28,7,1. All de Casteljau updates read the unmodified right neighbor when working in-place (increasing index); the right child's reversed endpoint order is correct. The early exit with no negatives certifies both children. Workspace storage reserves 70 levels, and splits occur only for levels <68. Ancestor references are stable and OpenMP workers own disjoint workspaces. Endpoints use grid size 2^24 with initial full width and recursive halvings only of widths ≥2, so each midpoint is exact. Only block 24 can defer, after six right halvings on every ratio, giving exactly [63/64,1]^4. Each deferred box must lie wholly in
$$
 [3/64,1/8]\times[1/16,3/16]^4\times[1/16,1/8].
$$
As a result, every point outside the joint target has all its coefficient polynomials nonnegative in a covering ratio block. Distinct subdivisions by coefficient are harmless because all normalized Bernstein basis functions are nonnegative and all slices share one scale.

Ordered v1 SHA-256:
- Python: `fc22c39a00363b68d1bbe2752aa52ae8b97354aafe5bda380ed291cd701ca01b`.
- C++: `6ac85bdbf60a315b6c42cbc1649265e52cda01cf1c5512453eccd8ec21e0452e`.
- Proof note: `bc576364963e87f480677f2133314f4a483306932509491857de58558a6f2528`.

Independent replay on 64-bit Linux with C++20, `-O3 -march=native -fopenmp`, OpenBLAS 1 thread, OpenMP 3 threads, pipefail enabled: both processes exited 0 with final `Ordered localization passed.` All 25×720 cases and all per-block counts matched. Total negative-node visits 550,064; maximum depth 38; 358 deferred leaves, solely in block 24. Wall time 332.68 s.

## Coarse diagonal bracket and glue

I independently replayed the v1 lower-bracket checker at $K_0=2367/500$: 553 certified leaves, 0 deferred. Its unclipped comparison is sound even if h(c₁) is negative: that lemma compares only **raw tree values**, not running maxima. Positivity of L_j forces h to be increasing everywhere relevant; each child has argument ≤ its cost and nonnegative multiplier. The identity $1-S_{\rm raw}=B-K_0L$ follows by telescoping the weighted nonroot recursion. In this identity L is total witness loss, unrelated to the state variables. On the diagonal all $Z_i=D_{i+1}$ for $i<5$, so the polynomial above specializes to the one tested at $K_0$. No circular use of an unrestricted lower bound is required.

For the other endpoint I independently enumerated exact rational best responses for
$$
 (a_1,a_2,a_3,a_4,a_5,x)=(6865,8810,10139,11095,11902,90870)/100000 .
$$
The tree has 17 distinct buyer values. The 19 cuts and 38 probes (all endpoints, all successive open cells and a tail) give the maximum welfare ratio at reserve 0 and
$$
 4.73905<B/L<4.73906.
$$
Thus $K_D=\inf B/L$ over the diagonal family belongs to $[4.734,4.73906)$. This particular witness does not purport to resolve any further digits.

The bridge uses `bellam_k6_local_v2.md` and `bellam_k6_local_checker_v2.cpp`, not v1 alone. Its K lower endpoint is 4734/1000; my generation run with C++20 and UBSAN completed 4,014,073 calls to depth 35 with 61,511 inactive-only, 275,862 strict-score and 1,669,664 derivative leaves. Source SHA-256: `aaff529da6a370e4c04ce322e5f3b83a328252c89ecda86125827ae61bb24202`. The local-v2 replay by the verifier's own author is not an independent second review of that lemma.

The remaining logical steps can be made without any sharp numerical isolation. In shifting an arbitrary seller to minimum zero, retain the original mean as required by the finite test, or equivalently note that subtracting the minimum only lowers the benchmark and leaves shifted losses unchanged. Thus a lower bound at shifted mean suffices. By the k=5 guarantee for the conditioned prefix, the low test passes. If the unrestricted guarantee were strictly below $K_D/(1+K_D)$, the canonical criterion would force a strictly failing high test for a six-atom seller. The inactive lemma rules out any vanishing high term, including the activation equality. The all-active bypass lemma rules out any skipped node. The audited ordered reduction places the resulting strict violation inside the exact initial local box with $K_D s>d$. The mixed ascent keeps the a's fixed, stays active, and reaches $R_i=1$ with $1/16\le s\le35/256$. No additional upper restriction of $1/8$ on the **final** s is permissible. The local raw identification guarantees $1-S=B-K_D L$ on that diagonal, now in the open family $0<x=1-s<1$; a strict diagonal violation is impossible by the infimum definition. Conversely each diagonal tree is feasible, so taking its infimum gives the other inequality. This concludes conditional gluing, not uniqueness of physical instances or equality for an unverified numerical candidate.

## Independent rational witness replay

```python

"""Exact rational k=5 upper bound. Stdlib only. Do not run under python -O."""
from fractions import Fraction as Q
from math import prod

if not __debug__:
    raise RuntimeError("Run without -O")

def family(alpha, x):
    """Return seller cost, CDF, mass; buyer values and unnormalized masses."""
    assert 0 < x < 1 and all(0 < a < 1 for a in alpha)
    P = [Q(1)]
    for a in alpha:
        P.append(P[-1]*(1-a))
    p = P[-1]
    c = [Q(0)]+[1-r*x for r in P[1:]]
    F = [p/r for r in P]
    f = [F[0]]+[y-z for y,z in zip(F[1:],F)]
    def E(v):
        return sum(w*max(0,v-u) for u,w in zip(c,f))
    B = {}
    def grow(v, mass):
        B[v] = B.get(v,0)+mass
        for i,a in enumerate(alpha,1):
            if c[i] >= v:
                break
            t = c[i]-a*(v-c[i])/(1-a)
            assert c[i-1] <= t < c[i] and t > 0
            grow(t, mass*f[i]*(v-c[i])/E(t))
    grow(Q(1),Q(1))
    return c,F,f,B

def audit(c,F,f,B):
    """Independent best response: enumerate all cells and endpoints, no use of family thresholds."""
    assert c[0]==0 and all(c[i]<c[i+1] for i in range(len(c)-1))
    assert all(w>0 for w in f+list(B.values())) and sum(f)==1
    assert all(F[i]==sum(f[:i+1]) for i in range(len(f)))
    M = sum(ci*fi for ci,fi in zip(c,f))
    def buyer(v,r):
        bids = [r]+[t for t in c if t>=r]
        choices = [(Q(0),M)]
        for t in bids:
            profit = sum(w*(v-t) for u,w in zip(c,f) if u<=t)
            wel = M+sum(w*(v-u) for u,w in zip(c,f) if u<=t)
            choices.append((profit,wel))
        best = max(q for q,w in choices)
        return min(w for q,w in choices if q==best)
    # Within each cost interval, candidate bids are the reserve and allowed
    # seller atoms. Only reserve profit changes, affinely with slope -F[j].
    # Shutdown switches at r=v. On each remaining open cell welfare is constant.
    cuts = set(c)|set(B)
    for v in B:
        for j in range(len(c)-1):
            for i in range(j+1,len(c)):
                t = v-(v-c[i])*F[i]/F[j]
                if c[j] <= t <= c[j+1]:
                    cuts.add(t)
    cuts = sorted(cuts)
    probes = cuts+[(l+r)/2 for l,r in zip(cuts,cuts[1:])]+[cuts[-1]+1]
    FB = sum(mass*sum(w*max(u,v) for u,w in zip(c,f)) for v,mass in B.items())
    W = [sum(mass*buyer(v,r) for v,mass in B.items()) for r in probes]
    assert max(W)==W[0]
    return max(W)/FB,len(cuts),len(probes),W,FB


*alpha,x=[Q(n,100000) for n in (6865,8810,10139,11095,11902,90870)]
c,F,f,B=family(alpha,x)
ratio,cuts,probes,W,FB=audit(c,F,f,B)
assert len(c)==6 and len(B)==17 and cuts==19 and probes==38
print('seller atoms, buyer atoms, cuts, probes', len(c),len(B),cuts,probes)
K=ratio/(1-ratio)
print(float(ratio),float(K))
assert Q(473905,100000)<K<Q(473906,100000)
print('4.73905 < K < 4.73906')
print(min(int((Q(473906,100000)-w/(FB-w))*10**10) for w in W))
```
