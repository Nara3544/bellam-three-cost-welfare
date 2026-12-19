# A finite cutoff for staircase equality

Conditional on the preceding EFFECTIVE_CONTACT and SHORT_STARTUP
proofs and their dependencies, H4 holds for k≥10²⁹+1. This
addresses the large-support range only. The main device is to
move the two *whole blocks* on either side of a strict profit
drop, using two separate one-sided motions.

Use high value one, seller CDF F, cumulative masses F_i, positive
costs c_i of masses u_i, q=F_0, top T, gain E and mean M.
Write g=γ_k, λ=1−g, K=g/λ, h=M/(Kq). Normalize the canonical
buyer to one high unit plus low measure Q of mass B. Use
w(s)=∫(v−s)₊d(δ₁+Q) and Y(s)=Q((s,T]).
Set e=10⁻¹¹. EFFECTIVE_CONTACT gives contact at every atom.
Now EFFECTIVE_STARTUP §6 applies by full activation (here
δ≤14/10²⁹<10⁻⁶). Each hazard is at most √(29δ)<e/2,
so β_i≤e and each physical cell has length at most e. Thus the cells

    [l_i,c_i],  l_i=c_i−β_i(1−c_i),  β_i=u_i/F_{i−1}

are disjoint up to endpoints, lie strictly above activation,
and have length at most e. In particular β_i≤6e. We use
q≥1/6, 1−T≥1/6, 1/6≤B≤36 and 1−q≥1/6. Indeed RATE §1
gives T≥λ, (1+B)T≤K(1−T) and total low gain ≥λ in
high units by top-pad equality. The high test requires
λ≤1−q. All claims below use only this finite setting.

## 1. A proxy for the first variation

Write P for the canonical probability prefix through one
at the attaining seller. By EFFECTIVE_CONTACT §3 it equals the
active raw solution with a.e. slope in [1/1000,80] above h.
Every positive edge to i at v selects its actual cutoff
t_i(v)=c_i−β_i(v−c_i) in [l_i,c_i), by strict increase.
Use the canonical tree with all occurrences counted. Its child
from parent weight b has weight b u_i(v−c_i)/E(t_i(v)).
In particular all low atoms associated with i have total
weight ≤80u_i w(c_i)≤160u_i, and

    Σ_{children of index i} b_child E(v_child)²
        ≤ u_i w(c_i) E(c_i).                                  (1)

On the active range take right-continuous values and put

    A(s)=Σ_{0<c_i≤s} u_i P(c_i),
    R=[(g−P)F+A]/E,      D=λB+∫_{(s,T]}(g−P(v))dQ(v),
    J=(1+Y)P+D−wR,       Z=E²J.

In particular D≥λ(B−Y). The raw derivative equation of
EFFECTIVE_CONTACT §3 gives |P'−R|≤7000e a.e.: the arguments
in A differ from the true cutoffs by at most e, costing 80e
in the numerator, and the derivative term costs at most 480e
after division. Here E≥1/80. Also |R|≤160.

## 2. Quantitative increase between nodes

Between seller and buyer atoms direct differentiation gives

    Z' = 2E[(1+Y)(gF+A)+FD] + (E²(1+Y)+wFE)(P'−R).

At seller i the jump is −g E(c_i)w(c_i)u_i. At a low buyer
atom of weight b it is −g E² b, including at coincidences
where both jumps add. For i<j, the buyer jumps in (c_i,c_j]
come only from indices i+1 through j, except possibly a child
of index j+1 exactly at c_j. That extra jump costs ≤960e.
Thus by (1) the remaining combined debits are at most

    2g Σ_{i<r≤j} E(c_r) w(c_r) u_r.

Each u_r equals the integral of F(s)/(1−c_r) over its cell.
There E(c_r)≤E(s)+e, w(c_r)≤w(s)≤2 and
1/(1−c_r)≤1/(1−s)+36e. Consequently the sum including
2g is at most

    2g ∫_{c_i}^{c_j} E w F/(1−s) ds + 200e.

The derivative error integrates to at most 39·7000e. Since
w/(1−s)≤1+TY and g(1−T)≥1/8, the remaining integrand is
at least 2EF[Y/8+λ(B−Y)]≥1/12000. Therefore

    Z(c_j)−Z(c_i) ≥ (c_j−c_i)/12000 − 300000e.               (2)

We will use the following scaled version, writing V=E(c_j):

    Z(c_j)−Z(c_i) ≥ (V²−E(c_i)²)/48 − 300000e V².            (2a)

Indeed the remaining integrand above is at least 2EF/48.
The extra buyer jump costs ≤960e V². The cell replacement
error before integration is ≤168e F, hence costs at most
168e V≤13440e V². For the derivative error use
|P'−R|≤(80/E+480)e, w≤2 and ds≤6 dE. Integrating from
E(c_i) to V and enlarging to [0,V] costs at most

    6e [37(40V²+160V³)+2(80V+240V²)] ≤ 130000e V²

since 1/80≤V≤1. This proves (2a).

No estimate here has an error proportional to the number of
atoms. The cancellation uses the actual low mass in each cell.

## 3. Two block motions

Suppose B_{j−1}>B_j for B_i=(1−c_i)F_i, j≥2.
For the first motion move all positive nodes i<j to
c_i+t(1−c_i). Separately move all i≥j to c_i−t(1−c_i).
For sufficiently small positive t both sellers X are ordered
contacts, since the affected profits have a common factor
1−t or 1+t respectively. Keep every mass fixed. At fixed k
take t arbitrarily small, in particular t<e and so small
that the swept cells remain above both activation points
(the original margin l₁−h is strictly positive).
The mean changes by at most t. The proof of EFFECTIVE_CONTACT
§3 applies unchanged: E_X≥1/80 on the active range, the same
β_i≤6e, and the raw prefix P_X has slopes between 1/1000
and 80 there. Its global upper bound one follows from the
finite support criterion at g for the alternative seller.

We may take ||P_X−P||∞≤e. Indeed all these prefixes are
80-Lipschitz including the inactive interval. Every uniform
subsequential limit as t tends to zero satisfies the original
raw equation above h by continuity of the finitely many
positive-part gains and affine cutoffs, and vanishes below h.
That equation is unique by recursion over costs. Compactness
proves the assertion without any rate in t.

Here are explicit bounds for the swept intervals. At points
s within 2e of c_i above activation,

    |P_X'(s)−R(c_i)| ≤ 200000e                                  (3)

a.e. To check this, original nodes in a window of radius 3e
have total mass ≤42e by integrating over their disjoint cells
of combined length at most 7e at density ≤6. This controls
the change in F and the change of summation indices in A.
Other terms of A cost ≤81e since prices move by at most e.
The change in P is ≤161e, the change in E at most 3e, and
|R(c_i)|≤160. Divide by E_X≥1/80 and include the raw slope
correction ≤80·2e·80+480e (new cutoff distances ≤2e).
These bounds imply (3). For points in the actual sweep of i,
the buyer mass between s and c_i including endpoints is
≤160·42e by the child bound and the same window. Hence

    |J_{k,P_X}(s)−J(c_i)| ≤ 10⁶e                                 (4)

a.e., using the notation of continuous/rate/CONTACT (3).
Indeed use 37·161e for the prefix change, twice 160·42e
for moving the buyer threshold, 36e for D's integrand change,
and 37·160e+2·200000e for w times the slope. The w bound
applies since the sweep stays above original activation.

For the correction of a moved node, use T_{P_X} from
continuous/rate/THEOREM (1). Both arguments for x swept
between old and new prices at v>x are within 2e of c_i
and above both activations by the small-t choice. By (3)
the absolute derivative in x is at most
(400000+2·80·6)e(v−x), including the first prefix difference.
Above v the correction vanishes continuously. Integration
against the original buyer costs at most 10⁶e per unit
displacement per unit mass since w(x)≤2. All unmoved
corrections cancel exactly. The comparison uses a common
pad above both tops and all lows and strictly below one,
as justified in CONTACT §2.

Thus the exact inequality CONTACT (3), divided by t, gives
with d_i=1−c_i,

    Σ_{i<j,i>0} u_i d_i J(c_i) ≥ −2·10⁶e Σ_{i<j,i>0} u_i d_i,
    Σ_{i≥j}     u_i d_i J(c_i) ≤  2·10⁶e Σ_{i≥j}     u_i d_i.    (5)

The signs use X−F negative on rightward sweeps and positive
on leftward sweeps. Contributions add even for overlapping
intervals. In particular the errors scale with each block's
own total mass, however small.

## 4. Uniform separation of the two block averages

In each block take averages with weights u_i d_i/E(c_i)².
Write i and r for independent draws in the left and right
blocks under these weights. By (5) the expected difference
Z(c_r)−Z(c_i) is at most 2·10⁶e times the expectation of
E(c_r)²+E(c_i)², hence at most 4·10⁶e times the expectation
of E(c_r)². Convexity and E(0)=0 give

    1−E(c_i)²/E(c_r)² ≥ 1−c_i/c_r ≥ c_r−c_i ≥ (F_r−F_i)/6,

where the last step follows from profit ordering. Apply
(2a) and divide by the positive expectation of E(c_r)².
The resulting lower bound is the mean of (F_r−F_i)/288
minus 300000e, now with right weights proportional to
u_r d_r, and the same left weights as before.

Split F_r−F_i at F_{j−1}. The left mean of F_{j−1}−F_i
is at least its mean under masses alone, because d_i/E(c_i)²
and this difference are both nonincreasing (pairwise
covariance identity). The right mean of F_r−F_{j−1} loses
at most a factor six versus masses alone, since 1/6≤d_r≤1.
Under masses alone the mean difference is ≥(1−q)/2−3e:
the right-endpoint mean on each cumulative interval exceeds
its midpoint by Σu_i²/(2Σu_i)≤3e. Thus the lower bound is

    (1/12−3e)/(6·288) − 300000e > 4·10⁶e,

a contradiction. There can be no strict drop. All positive
profit levels therefore coincide, with zero strictly higher
by activation. The attaining seller belongs to the staircase
family, giving γ_k=τ_D^(k) by the staircase upper bound and
the definition of its optimum. No claim is made here for
8≤k≤10²⁹.

## Dependencies and independent check

For the opening constants use 4<K≤91/20 from FAMILY and
SHORT_STARTUP, hence g≥3/4 and λ≥1/6. Ordered contact gives
q≥1−T. At the binding high test, zero trades for every
reserve through T, so the possible loss is at most 1−q.
For the final identification put a_i=u_i/F_i and s=l₁.
Then 0<s<1 and F_i(1−c_i)=q(1−s) for i>0. The high test
is tight, and its raw score agrees with its canonical score
at every descendant by §1. Thus DIAGONAL_TELESCOPING's
identity 1−S_raw=B_k−K L_k gives K=B_k/L_k≥K_D^(k).
The reverse inequality is its staircase upper bound.

A separate read-only review of §§1–4 rederived the derivative,
both jumps, debit bounds, block signs and common-pad comparison.
It requested the opening constant justifications above. It did
not certify the upstream proofs. Run python3 -B verify_effective_drops.py
for rational checks of the scalar budgets and sample identities.
