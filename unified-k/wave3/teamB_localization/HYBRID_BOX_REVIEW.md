# Independent audit of HYBRID_BOX.md and verify_hybrid_box.cpp

Auditor: independent review (Mistral Vibe, mistral-5-0-flash).
Scope: every scalar reduction in HYBRID_BOX.md §1–6 cross-checked against
HAZARD_ROWS.md, FIRST_SIGN.md, HYBRID.md, PREFIX_INTEGRAL.md; every
inequality direction verified; all floating enclosures audited; replay tested.

## Replay result

Compiled with `clang++ -std=c++17 -O3 -ffp-contract=off` (matching the
command in the source's first line). Ran to completion:

```
slice 0 cumulative 44047
slice 1 cumulative 331448
slice 2 cumulative 1001617
slice 3 cumulative 3219692
slice 4 cumulative 23238039
slice 5 cumulative 36590326
slice 6 cumulative 36601705
slice 7 cumulative 36602846
slice 8 cumulative 36603453
slice 9 cumulative 36604160
slice 10 cumulative 36604681
slice 11 cumulative 36604910
slice 12 cumulative 36605067
slice 13 cumulative 36605138
slice 14 cumulative 36605169
slice 15 cumulative 36605182
PASS 36605182
```

Exit code 0. No box hit the 5×10⁸ node cap or the 1e-5 weighted-width
floor. Replay passes on this machine (Apple Silicon, clang, IEEE binary64
round-to-nearest, FMA contraction disabled).

## What checks out

### Interval arithmetic primitives

- `lo`/`hi` pad by `|x|·2⁻⁵¹ + 2⁻¹⁰⁰⁰`. The relative padding 2⁻⁵¹ is 4× the
  binary64 unit roundoff 2⁻⁵³, leaving margin for the second-order rounding
  in computing the padding itself. The absolute 2⁻¹⁰⁰⁰ covers underflow to
  zero and denormal results (smallest denormal gap is 2⁻¹⁰⁷⁴, half-gap
  2⁻¹⁰⁷⁵ < 2⁻¹⁰⁰⁰). Sound.
- `exp1` traced coefficient-by-coefficient through the Horner loop
  (`s=1+x*s/i`, i=10..1): the result is exactly the degree-10 Taylor
  polynomial Σ xⁿ/n!. For x ≥ 0 every omitted term is positive, so
  T₁₀(x) ≤ exp(x). The call site wraps the argument in `max(0., …)`, so the
  lower-bound direction is valid. Sound.
- `logR` uses `frexp` to write 1+x = f·2ᵏ with 1≤f<2, then
  2·atanh((f−1)/(f+1)) through degree 23 plus k·log 2. Verified:
  - f−1 is exact by Sterbenz (f∈[1,2)).
  - Tail bound: z=(f−1)/(f+1) ≤ 1/3, omitted tail
    ≤ 2·3⁻²⁵/(25·(1−1/9)) < 2·10⁻¹³. Matches the document.
  - log 2 constant 0.6931471805599453 differs from true log 2 by < 10⁻¹⁵;
    with |k|≤23 the accumulated error is < 2.5·10⁻¹⁵.
  - The ±10⁻¹⁰ padding covers all of these with ~300× margin.
  - Monotonicity: log(1+a/r) increases in a, decreases in r, so
    a.l/r.h and a.h/r.l are the correct extremes. Sound.
- `operator/` aborts on non-positive denominator and encloses the reciprocal
  via `lo(1/b.h)`, `hi(1/b.l)` — correct direction since 1/b decreases in b.
- `operator*` uses the four-product min/max for general intervals and the
  direct product for nonnegative intervals. Standard and correct.
- `integral(a,r)` = a²/4 − ra/2 + r²·log(1+a/r)/2 matches the antiderivative
  of p²/(2(r+p)) derived from FIRST_SIGN.md. The definite integral
  integral(A,r) − integral(u,r) reproduces FIRST_SIGN's
  (A²−u²)/4 − r(A−u)/2 + r²·log((r+A)/R)/2 exactly.

### §1 — inv lower bound

1/q ≥ exp(A−u−b)/[(1−u)(1−b)] follows from 1/(1−a) ≥ exp(a) applied to all
hazards except u and b, keeping the exact 1/(1−u), 1/(1−b) factors. The
function f(A,u,b) = exp(A−u−b)/[(1−u)(1−b)] was verified to increase in each
of A, u, b (∂f/∂u = f·u/(1−u) > 0, etc.). The code's
`max(0, A.l−u.l−b.l)` correctly handles the feasibility constraint A ≥ u+b:
when A.l < u.l+b.l the constrained minimum sits on the A=u+b boundary with
exponent 0, which is exactly what max(0,·) produces. Sound.

### §2 — g, L, h, dh

- The b-cell correction b²[1−r²/(r+P)²]/4 was verified to equal
  f'(P)·b²/2 where f(p)=p²/(2(r+p)), f'(p)=p(2r+p)/(2(r+p)²). The code
  uses b.l, r.h, P.l — the extremes that MINIMIZE the correction, which is
  the conservative choice for a subtraction from an upper bound. Correct.
- The second correction b²·log(1+T/U)/2 applies to later cells only; the
  document's no-overlap claim is consistent with the cell decomposition.
- L separation: L′ = u/r + log(D/R) + b/D + log(1+T/U) satisfies
  L′ − L_FIRST_SIGN = b/D − log(1+b/D) ≥ 0, and L′ ≤ H because each
  replaced root-child term is bounded below by its left-rectangle integral.
  The code takes max(L, L′) = L′. Valid improvement.
- Deeper-nodes bound (G−A)/(r+A): from Σw(r+b_v)=G−A and r+b_v ≤ r+A,
  giving Σw ≥ (G−A)/(r+A). Direction is correct (lower bound on H
  contribution), distinct from FIRST_SIGN's upper bound (G−A)/r.
- h = min(A/r, (g−y)/d−1) and dh = min(r, (g−y)/(1+L)) derived correctly
  from G ≥ y+(1+H)d and δ < Kr.

### §3 — Z, e₁, stationarity iteration

- Identity C(1+H)/K = G + H(1+r+A)/K verified algebraically from
  KG = C+δH and C = δ+1+r+A.
- The quadratic bound: C(1+H)/K = (1+H)(G − Hδ/K) ≤ (1+H)(g−Hd)
  = g+(g−d)H−dH². Correct.
- Maximum of the quadratic at H=(g−d)/(2d) gives g+(g−d)²/(4d); the code's
  branch `(2*d*h+d-g).h<=0` correctly detects when the constrained maximum
  at H=h applies instead, giving g+h(g−d(1+h)). Both branches verified.
- e₁ lower bound A−RH+u²/r matches FIRST_SIGN's e ≥ max(0, A−RH+u²/r).
  Upper bound A−u−R·log((r+A)/R) matches the HAZARD_ROWS exact suffix moment
  e = t−U·W applied to the suffix after removing the first child (t=A−u,
  U=R). Correct.
- First stationarity inequality used two ways:
  (a) As a rejection test: the code uses eu (upper bound on e₁) in both
      `+d*eu/R` and `−eu`. The net coefficient on e₁ is (d/R−1) < 0 (since
      d < r < R), so using eu ≥ e₁ makes the expression SMALLER — conservative
      for a lower bound. Verified.
  (b) As a dh upper bound: the implicit inequality
      d·(R/r²+eu/R) ≤ 1+eu − R·(d+y)(1+L)/((1+r)(1−u))
      has d on both sides. The code's interval evaluation automatically uses
      d.l in the numerator (making it larger) and the denominator minimum
      (making the fraction larger), both conservative for an upper bound.
      Verified through the interval arithmetic semantics.
- Second inequality lower bound d ≥ r²(1/R − Z/((1+r)(1−u)(1+e))): using
  the lower bound e in the denominator makes the subtracted fraction larger,
  the RHS smaller — conservative for a lower bound. Correct.
- Radial rejection: the three conditions (lhs<0; lhs²<4·zz·yy; AM-GM
  endpoint check with zz ≥ yy·v²) are valid necessary conditions for
  FIRST_SIGN's radial inequality divided by κ. The mapping
  Z/κ = g−y, zz=(g−y)J, yy=A/(κ(1+r)), v=1+h is correct.

### §4 — suffix bounds and late tests

- m = T−U·log(1+T/U) as upper bound on e: ∂e/∂T > 0, ∂e/∂U < 0, so the
  maximum is at T.h, U.l — exactly what the code computes. Correct.
- W = (1+U)log(1+T/U)−T as lower bound on W−e (sum of weighted α):
  ∂g/∂T = (1−T)/(U+T), so g increases in T for T≤1; minimum at T.l, U.h.
  The `if(T.h>1) W=0` guard correctly handles the regime where the minimum
  could shift. Matches the document's "use zero when T might exceed 1".
- Late test (`late` lambda): initially appeared to be missing the
  −q₀(N/K)·e term from HAZARD_ROWS (3). Resolved: the W in HYBRID_BOX §4 is
  explicitly "below the sum of weighted α", i.e., W_code = W_HR − e. The
  q₀N·W_HR − q₀N·e terms in (3) combine into q₀N·(W_HR−e) = q₀N·W_code.
  The code is correct; the notation clash between HAZARD_ROWS' W and
  HYBRID_BOX's W is confusing but not an error.
- P>1 conservative slope P/D instead of 1/D: explicitly acknowledged in the
  document (§4, "When P>1 use P/D as a conservative upper slope in K units").
  Since p/K is subtracted, a larger value is conservative. Correct.
- Original late test from HYBRID.md: the min(zH, z·log) branch is correctly
  handled — for z≥0 the code's lower bound uses z·max(0,M.l) ≤ z·M (since
  H ≥ log(1+t/(D+b))); for z<0 it uses z·h.h ≤ z·H. Both conservative.
- The third late test uses only d (not both endpoints): valid because the
  only d-dependent term is (1+L)(d+y)/(1−b) with positive coefficient, so
  the affine minimum is at d.l. Correct.

### §5 — w bounds and the (C(1+H)/(1−b)−H)/K claim

- The three upper bounds on w (T/U; h−u/r−log(D/R)−b/D; M+excess/U²+
  integral(T,U)/U) are each correctly derived. The excess bound from
  FIRST_SIGN's rectangle error via exp(error) ≥ 1+error was verified:
  y ≤ (δ/K − d_inv)·κ/((1+r)·inv) with d_inv = ((1+r)(inv−1)−A)/κ.
- The document's claim
  (C(1+H)/(1−b)−H)/K ≥ (d+y)(1+L)/(1−b) − L/κ
  was initially suspected to have a wrong inequality direction on −H/K vs
  −L/κ. Full algebraic derivation resolves it: writing
  C(1+H)−H(1−b) = Kd(1+H) + (1+r+A) + H(r+A+b), dividing by K(1−b), and
  applying H≥L, K≤κ term by term, the inequality reduces to
  L(r+A+b)/κ ≥ L·y − L(1−b)/κ, which is an equality after substituting
  y=(1+r+A)/κ. The "grouping" hint in the document is essentially correct.
  Claim verified.

### §6 — early/middle tests with covariance loss

- Loss formula pos(D(P−u)−R(1−P+u))·P/(1−P+u) matches the document and
  PREFIX_INTEGRAL's modified precondition (r+P)(P−u) ≤ R(1−P+u).
- The early log bound DL/P−1 ≥ P/(2D) was proven via
  log(D/r) = ∫₀^P dt/(r+t) = P/D + ∫₀^P (P−t)/(D(r+t)) dt
  ≥ P/D + P²/(2D²). Correct.
- The middle test's F term uses P.l, r.h for both summands — verified
  monotonicity: P²/(r(r+P)²) increases in P, decreases in r; and
  log(1+P/r)−P/(r+P) increases in P, decreases in r. So F is the true
  minimum of the bracket over the box. Correct.
- The RHS term 2(P.h − r.l·logR(P.h, r.l)): ∂(P−rL)/∂P > 0 and
  ∂(P−rL)/∂r < 0, so the maximum is at P.h, r.l — exactly what the code
  computes. Correct.
- The `add` term matches PREFIX_INTEGRAL's first-cell correction exactly,
  with pos() ensuring a conservative (non-negative) contribution.

## Substantive objections

### Objection 1 (high): undocumented +f·N·pos(w−m) term in the §5 test

The code line
```
if(((d+y)*(1+L)/(1-b)-L/k-1-(sq(P)/2-d)/D-w-b*p*m+f*N*pos(w-m)).l>0)return true;
```
contains a term `+f*N*pos(w-m)` that is NOT described anywhere in
HYBRID_BOX.md. The document §5 only states the lower bound
(C(1+H)/(1−b)−H)/K ≥ (d+y)(1+L)/(1−b)−L/κ and the three upper bounds on w.

Analysis of the term's validity: the test derives from HAZARD_ROWS (2),
rearranged as
  C(1+H)/(1−b) − H − N₀ − K·W + q₀N(W−e) − b·p·e ≤ 0.
The code's expression is meant to be a lower bound on this LHS (divided by
K). The term +q₀(N/K)(W−e) requires a LOWER bound on W−e. The code uses
pos(w−m), but:
- w is an UPPER bound on W (the suffix weight),
- m is an UPPER bound on e.

W−e ≥ pos(w−m) does NOT hold in general. Counter-example: W=e=5 (so W−e=0)
with w=10, m=3 gives pos(w−m)=7 > 0 = W−e. The slack in the upper bound on
W can exceed the slack in the upper bound on e by an arbitrary amount.

When pos(w−m) > 0, the code's expression is LARGER than the true LHS/K,
so `.l > 0` does not imply the true LHS > 0. This can cause FALSE
REJECTIONS — boxes that contain feasible points may be discarded.

The valid lower bound on W−e available in the code is W (§4's W, from
HAZARD_ROWS' W−e ≥ (1+U)log(1+T/U)−T), or simply 0. Using pos(w−m)
instead is unjustified.

Severity: high. The term appears only in the code, not in the document, and
its direction of enclosure is wrong. Recommend either removing the term or
providing a proof that W−e ≥ pos(w−m) under the box constraints.

Note: the replay PASS does not clear this objection — false rejections also
produce PASS. The term may be rarely active (pos(w−m)>0 requires w>m), but
"rarely active" is not "never active."

### Objection 2 (medium): logR monomial rounding-factor count unverified

The document claims "each expanded positive monomial uses fewer than 160
rounding factors or their inverses. Its relative error is below 10⁻¹³."
This count was not independently verified for every expression. The most
complex expressions (e.g., the middle test's
`d*(F+add+P*b*W/sq(D))−(1+A−r*L)*2*(P.h−r.l*logR(P.h,r.l))−(1+m)*b*P/D`)
involve dozens of interval operations, each contributing a 2⁻⁵¹ relative
padding. A rough count for this single expression exceeds 100 operations;
whether all expressions stay under 160 with the claimed 10⁻¹³ bound is
plausible but not proven in the document. Recommend tabulating the worst
case.

### Objection 3 (low): r ≥ 2⁻²⁰ claim relies on rejection ordering

The document states "r≥2⁻²⁰ by the minimum split width." The minimum split
width is 1e-5 ≈ 2⁻¹⁷, and boxes with r.l ≤ 0 return false (split further)
rather than being rejected. The claim depends on the `d.l >= r.h` rejection
firing before the `r.l <= 0` check for all boxes that would otherwise
reach logR with tiny r. This is plausible (δ/K lower bound exceeds tiny r.h)
but not proven in the document. If any box reached logR with r < 2⁻²⁰,
the frexp exponent bound |k| ≤ 23 could be exceeded. Recommend adding an
explicit assertion.

### Objection 4 (low): notation clash W between HAZARD_ROWS and HYBRID_BOX

HAZARD_ROWS defines W = Σw (sum of weights) and e = Σw·l. HYBRID_BOX §4
redefines W as a lower bound on W_HR − e (the sum of weighted α). This is
correctly used in the code but is a significant notation overload that
makes cross-checking error-prone. The late-test correctness depends
entirely on reading HYBRID_BOX's W as W_HR − e. Recommend renaming.

## Summary

The replay passes (36,605,182 nodes). The interval arithmetic primitives
are sound. The scalar reductions in §1–§4 and §6 are correctly derived and
correctly enclosed. The document's subtle claim in §5 about
(C(1+H)/(1−b)−H)/K is algebraically valid. One high-severity objection
(Objection 1: the undocumented +f·N·pos(w−m) term with wrong enclosure
direction) and three lower-severity objections are reported. Objection 1
should be resolved before this is relied upon as an all-k LOCAL theorem.
