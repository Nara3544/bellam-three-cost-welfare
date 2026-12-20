# AUDIT_FIRST_PAIR_FLOW — independent adversarial audit

## Verdict

**No algebraic error or counterexample was found in the targeted first-pair
proof.** The outgoing-flow argument, the polynomial certificate for (10), the
strict first-pair G argument, and the equal-pair derivative sign all recompute
correctly on their stated domains.

The conclusion is not unrestricted. It applies to the first pair of a
seven-hazard equal-profit diagonal tree, with positive hazards in the open unit
cube (and the stated caps for the H certificate), fixed `r>0`, and `A<1` for the
final H sign. The ordering conclusion at a hypothetical sub-milestone minimizer
additionally inherits the interior-attainment and scalar-domain hypotheses of
`DIAG_STATIONARY`; it is not a theorem about an arbitrary boundary minimum,
other pairs, or off-diagonal sellers.

Audited sources:

* [FIRST_PAIR_WEIGHT.md:246-292](FIRST_PAIR_WEIGHT.md#L246), the second section numbered §10, "Aggregate proof via the outgoing flow".
* [SWAP_ORDER.md:336-367](SWAP_ORDER.md#L336), the second section numbered §9, "Strict gain improvement for the first pair".
* [first_pair_flow.py:1-32](first_pair_flow.py#L1).

No git or delegation was used. Checks were run single core. Only this audit
file was written.

## 1. Independent recomputation of inequality (10)

Write the three completions from §2 as `T1+T2+T3`. Direct expansion gives

```
T2+T3 = v(1-t)(r+u)/[(r+u+vt)(r+u(1-vt))].
```

Thus, with

```
d = r+u(1-v)t,  e = r+u+vt,  f = r+u(1-vt),
N = u(1-(1-v)t)ef + v(1-t)d(r+u),
```

we have `h(u,v,t)=N/D` with `D=def`. Let `N',D'` be the corresponding
numerator and denominator after exchanging `u` and `v`. Independently forming
the difference gives

```
Delta h = h(v,u,t)-h(u,v,t)
        = (N'D-ND')/(DD')
        = uv(u-v) C/(DD'),
C = (N'D-ND')/(uv(u-v)).
```

The division by `uv(u-v)` is formal polynomial division; the strict domain
`0<v<u` makes the cancelled factor positive. With

```
R = uv(u-v)/[r(r+u)(r+v)],
S = r+u+v+1-t,
```

inequality (10) is exactly equivalent, after clearing positive denominators,
to

```
gap := S DD' - C r(r+u)(r+v)(1-u)(1-v) >= 0.
```

This is the polynomial constructed in `first_pair_flow.py`; in particular, the
script's `m*d-n*e` is `N'D-ND'`, not a different sign convention.

For `0<v<u<=3/10`, `r>0`, and `0<=t<=1`, all of `d,e,f` and their swapped
counterparts are strictly positive. The certificate therefore has no hidden
denominator-clearing sign reversal.

### Certificate replay

The supplied replay completed with:

```
PASS first-pair flow (7, 7, 7, 7) 3359 coefficients
```

An independent transcription of the completion formulas gave a zero residual
for the `T2+T3` identity and for the factored difference numerator. The gap has
degree `(7,7,7,7)` in `(u,v,r,t)` and 494 terms before transformation.

For each of `u,v,t`, the map `y=bz/(1+z)`, followed by multiplication by
`(1+z)^D` (and by `10^D` for `b=3/10`), maps nonnegative `z` to `0<=y<b`.
A separate dictionary implementation of the coefficient transformation found
no negative or noninteger final coefficients; `r` remains a generator, so its
powers are also covered by the coefficient sign check. Direct exact evaluations
of the transformed polynomial against the original gap, including the clearing
factors, had zero residual at the tested points. Nonnegative coefficients prove
nonnegativity for finite nonnegative `z` and `r>=0`; continuity then includes
`y=b`, as the note states.

As an additional counterexample screen, 2,500 exact rational `(u,v,r,t)`
cases and 64 explicit endpoint/extreme-scale cases passed. A 250,000-case float
screen found no substantive violation. Its sole negative displayed margin,
`-3.1e-26` at `t=1`, was rechecked using the exact binary rational inputs and
was positive (`2.42e-26`), consistent with floating-point cancellation.

## 2. Flow cancellation and the aggregate H sign

For a nonempty prefix `P` ending at `(j,z)`, put

```
D_P = r+p_j+z,
t_P = (1-z) Pi_j,  Pi_j = prod_{2<=l<j}(1-a_l).
```

For an outgoing high-rank edge `P -> C` through rank `i`, define

```
s_i = (1-z) prod_{i<l<j}(1-a_l),
g_i = a_i(1-s_i).
```

The normalized recursion gives `w_C=w_P g_i/D_C`, hence the exact child
cancellation identity

```
w_P g_i = w_C D_C.
```

The telescoping product identity

```
sum_{i=2}^{j-1} a_i prod_{i<l<j}(1-a_l) = 1-Pi_j
```

gives the outgoing-gain sum per unit `w_P` as

```
sum_{i=2}^{j-1} g_i
 = p_j-u-v-(1-z)(1-Pi_j).
```

Consequently,

```
D_P - sum_{i=2}^{j-1} g_i = r+u+v+1-t_P.
```

Multiplying by `w_P` and summing over nonempty prefixes cancels every child
`w_C D_C` against its parent's outgoing gain. Only depth-one children of the
root remain, whose total normalized gain is `sum_{i=2}^6 a_i=A-u-v`. Therefore

```
sum_{P nonempty} w_P(r+u+v+1-t_P) = A-u-v.
```

The empty prefix has `w=1`, `t=0`, and `Delta h(0)=-R`. Applying (10) only to
the nonempty prefixes yields

```
Delta H <= -R + R(A-u-v)/[(1-u)(1-v)]
        = -R(1-A+uv)/[(1-u)(1-v)].
```

For `u>v>0` and `A<1`, `R>0` and `1-A+uv>0`, so `Delta H<0` strictly. This
argument does not need a uniform near-diagonal margin or strict activation.

An independent Fraction-arithmetic implementation of the full tree and the
prefix tree checked, at 200 broad rational configurations (including very
small and very large `r`, near-cap pairs, and `A<1`):

* every parent outgoing gain equals its child's `wD`;
* every per-prefix flow identity and the final `A-u-v` sum;
* the prefix decomposition against a separately evaluated full-tree `Delta H`;
* the final upper bound and strict `Delta H<0`, `Delta G>0` signs.

All 200 passed. The repository's own `first_pair_gain.py` (9 exact
regressions), `first_pair_weight.py decompose` (8 exact points), and `root`
(200 exact triples) also passed.

## 3. SWAP_ORDER §9 and the equality derivative

For G, the direct two-edge gain is

```
u[1-(1-v)t]+v(1-t) = (u+v)(1-t)+uvt,
```

which is symmetric. The remaining `1 -> 0` path contributes the swap change

```
uv t(1-t)(u-v)(r+u+v)/[(r+v+ut)(r+u+vt)].
```

For hazards in `(0,1)`, prefix parameters satisfy `0<=t<=1`; every term is
nonnegative when `u>v`. The 0-based root edge to rank 3 has positive weight and
`t=1-a_2` in `(0,1)`, so at least one term is strictly positive. This proves
`Delta G>0`, and after division by `u-v`, the equal-pair directional derivative
satisfies `D G := partial_1 G-partial_0 G >0` (the weaker `>=0` in
`FIRST_PAIR_WEIGHT` is also sufficient below).

For H, take `(u,v)=(s+eps,s)` and compare with the swapped `(s,s+eps)`, with
`eps>0`. Dividing the aggregate H bound by `eps` and letting `eps` tend to zero
gives, at the limiting equal-pair point (where `A<1`),

```
D H := partial_1 H-partial_0 H
     <= -s^2(1-A+s^2)/[r(r+s)^2(1-s)^2] < 0.
```

In the direction `(da_0,da_1)=(-1,+1)` at `a_0=a_1=s`, direct differentiation
gives `D q=D A=D M=0`; the equal values of the two hazards are essential for
`D q=0`. Since `x` is fixed,

```
D K = (M G D H-B D G)/(q x G^2) < 0,
```

using `M,B,q,x,G>0` and the signs above. Thus an interior minimum cannot have
`a_0=a_1`: the feasible ordered direction strictly decreases K. An inverted
pair is separately excluded by the finite swap. At the intended interior
sub-milestone minimizing diagonal in the stated scalar domain, this leaves
`a_0<a_1` for the first pair only.

An independent dual-number implementation of the normalized tree checked 120
exact equal-pair configurations. In every case `D q=D A=D M=0` exactly,
`D H<0`, `D G>0`, and `D K<0`; the H derivative also obeyed the displayed
upper bound. Exact finite differences at `eps=10^-7` had the same signs.

## 4. Caveats and documentation findings

These do not overturn the recomputed mathematics, but they matter when citing
the result:

1. **Make the odds reduction explicit.** `Delta G>0` alone does not imply that
   `B/L` decreases. The last step also uses `Delta H<0` and `M,B,q,x,G,G'>0` in
   the identity from `SWAP_ORDER` §2. Those signs are proved on `D'` there
   (including `M>0`), so the intended conclusion stands, but §10 should cite
   that lemma rather than appearing to follow from §9 alone.
2. **Interior attainment is a real hypothesis.** The derivative excludes an
   interior equal-pair minimum. The broader ordering sentence must inherit
   `DIAG_STATIONARY` §1's interior-attainment theorem and §10's scalar domain;
   it does not by itself exclude a boundary minimum. Later pairs remain open.
3. **Clarify “open seven-hazard vector.”** The G proof uses `0<a_i<1` for all
   seven hazards, not merely positivity: the latter alone does not ensure
   `0<=t<=1` or nonnegative contributions. If “open” means the open unit cube,
   the claim is correctly scoped; otherwise the wording is too broad.
4. **Stale status text should be reconciled.** `FIRST_PAIR_WEIGHT` §§6 and 9
   still say no analytic SWAP-H proof exists and describe it as conjectured,
   while the later §10 supplies the proof. `SWAP_ORDER` §9 line 367 still says
   the full odds sign is open. Both files also contain duplicate §9/§10
   numbering, which makes citations ambiguous.
5. **Replay/scope labels are inconsistent.** The top of `FIRST_PAIR_WEIGHT`
   says standard library only, but its new replay requires SymPy. It also names
   the `3/125000` floor while `SWAP_ORDER` §9 refers to a current `3/50000`
   floor. The new flow argument does not use either positive floor, so this is
   a documentation/reproducibility issue rather than a detected mathematical
   gap.

## Bottom line

The targeted first-pair flow proof survives independent adversarial recomputation.
The safe citation is: **for an inverted first pair, strict H decrease and G
increase on the stated positive seven-hazard domain, hence strict odds improvement with the
`SWAP_ORDER` sign lemma; strict `a_0<a_1` at the intended interior
sub-milestone minimizer, with no claim for later pairs or unrestricted boundary
cases.**
