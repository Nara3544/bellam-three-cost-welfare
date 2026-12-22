# Independent review of LIVE_GAP.md, live_gap.py, verify_live_gap.py

**Verdict.** No mathematical error found in the count or the
multiplier. The count m=N−2 is correctly derived from the inter-cost
interval structure beyond d; the strengthened lower bound
pT ≥ J²/(2mp)(1+2J/(3mp)) re-derives exactly from BRIDGE §1
definitions; the fixed-point replacement in live_gap.py encodes
(1+1/q)·[J²/(2mP)+J³/(3m²P²)] with all rounding directions
conservative; and the new expression is everywhere ≥ the old one
(min ratio 1.039 over the full test grid). Three non-blocking
objections are recorded in §5; the most substantive is O1
(verify_live_gap.py does not cover n=120, which verify_117.py
uses). Per instruction I did not run the full startup integral
replay or trace the complete transformation chain from
verify_mean_gap.py; the wiring of `charge` into verify_117/121/125
was confirmed by grep only.

## Scope and method

Reviewed: LIVE_GAP.md, live_gap.py, verify_live_gap.py in this
directory, against continuous/global/BRIDGE.md (especially (1),
(9), §1 definitions, §5 startup parameterization) and
FINITE_GAP.md / FINITE_GAP_REVIEW.md in this directory.

Executed (all cheap):
- `python3 -B verify_live_gap.py` → `PASS 2952`.
- Independent numerical verification of the integrand bound
  1/P₀−1/P ≥ u/p²+u²/p³ on 20 000 random sawtooth pieces
  (0 failures, min ratio 1.0013).
- Independent numerical verification of the algebraic step
  u/((p−u)p) ≥ u/p²+u²/p³ on 50 000 random (p,u) pairs
  (0 failures).
- Independent numerical verification of Jensen
  Σvᵢ² ≥ J²/m and Σvᵢ³ ≥ J³/m² on 5 000 random partitions
  (0 failures).
- Independent numerical verification of the full chain
  pT ≥ J²/(2mp)(1+2J/(3mp)) on 5 000 random multi-piece
  instances (0 failures).
- Exact-Fraction symbolic decode of the new fixed-point expression
  vs the test's `exact` formula: identical on all sampled points.
- Old-vs-new comparison over the full verify_live_gap.py grid:
  new ≥ old everywhere, min ratio 1.039474.

## 1. Count (m = N−2) — verified

LIVE_GAP.md writes N for the upper support count in a window,
m=N−2, and claims the contact d=1+L sits at cost c_l with l≥1,
leaving k−1−l ≤ m inter-cost intervals from d to the final cost,
each contributing at most one noncontact part, with only contact
after the final cost.

Re-derived with 0-indexed costs c₀<…<c_{k−1}:

1. **Intervals from d.** If d=c_l, the inter-cost intervals from d
   to c_{k−1} are [c_l,c_{l+1}],…,[c_{k−2},c_{k−1}], numbering
   k−1−l. With l≥1 this is ≤k−2, and with k≤N it is ≤N−2=m. ✓
2. **One noncontact part per interval.** On an inter-cost interval
   F is constant so x is constant and P₀′=−1 (BRIDGE §1);
   P=max(P₀,M) with M constant (the best future cost bid). The
   noncontact set {P>P₀}={M>P₀} is a single tail interval since P₀
   is strictly declining. ✓ (Same argument as FINITE_GAP_REVIEW
   §1.2.)
3. **Terminal interval all contact.** On [t,S], P=S−z=P₀ (BRIDGE
   §1), so zero noncontact length. ✓
4. **Comparison with FINITE_GAP.** FINITE_GAP used count k; its own
   review (§1.2) noted the true bound is k−1 (loose by one).
   LIVE_GAP's m=N−2 saves one more by exploiting l≥1 (d is not at
   the first cost). When N=k the new count k−2 is tighter than the
   old effective k−1 by exactly 1; when N>k the bound remains
   valid (conservative) since m=N−2 ≥ k−2 ≥ k−1−l. ✓

The l≥1 premise (d is at or after the second cost) is consistent
with the BRIDGE §5 startup structure: level 1 is the activation
level E(ℓ)=1, the canonical prefix vanishes through it, and d=1+L
with L>0 lies strictly above it. The note does not spell this out
(see O2).

## 2. Multiplier: the integral bound — verified

LIVE_GAP.md claims that on a noncontact piece at distance u from
its start, P−P₀≥u and P≤p, hence 1/P₀−1/P ≥ u/p²+u²/p³, and
integrating with Jensen applied separately to both powers gives

    pT := p∫_d^S (1/P₀−1/P) ≥ J²/(2mp)(1+2J/(3mp)).

Re-derived:

1. **Gap growth.** On a noncontact piece P is constant and P₀
   declines at slope −1, so the gap P−P₀ grows at rate 1 from a
   nonnegative initial value: P−P₀ ≥ u. ✓
2. **Integrand bound.** 1/P₀−1/P = (P−P₀)/(P₀P) ≥ u/(P₀P). With
   P₀ ≤ P−u ≤ p−u and P ≤ p (P nonincreasing, P(1)=p):
   1/P₀−1/P ≥ u/((p−u)p) = (u/p²)·1/(1−u/p) ≥ (u/p²)(1+u/p)
   = u/p²+u²/p³, using 1/(1−x) ≥ 1+x for 0≤x<1. ✓
   Confirmed numerically on 20 000 random pieces (0 failures).
3. **Per-piece integral.** ∫₀^{vᵢ}(u/p²+u²/p³)du =
   vᵢ²/(2p²)+vᵢ³/(3p³). ✓
4. **Jensen.** Σvᵢ² ≥ (Σvᵢ)²/m = J²/m (Cauchy–Schwarz) and
   Σvᵢ³ ≥ (Σvᵢ)³/m² = J³/m² (power mean). Both confirmed
   numerically on 5 000 random partitions. ✓
5. **Assembly.** ∫_d^S ≥ J²/(2mp²)+J³/(3m²p³); multiplying by p:
   pT ≥ J²/(2mp)+J³/(3m²p²) = J²/(2mp)(1+2J/(3mp)). ✓
   Confirmed numerically on 5 000 random multi-piece instances. ✓

This strictly improves FINITE_GAP's pT ≥ J²/(2kp) in three ways:
smaller count (m=N−2 vs k), the cubic correction factor
(1+2J/(3mp)) ≥ 1, and (in the code) the retained (1+1/q) factor.

## 3. The BRIDGE (1)/(9) assembly — verified

LIVE_GAP.md retains the tail integral T in the exponent alongside
the startup integral I/p. From BRIDGE (1),
Y(1)/Ȳ(1)=exp∫₁^S(1/P₀−1/P)=exp(I/p+T) since the startup hole
[1,d) contributes ∫₀^L g/(p(p−g))ds = I/p (there P=p constant,
g=p−P₀) and the tail [d,S] contributes T; the two have disjoint
interiors. With exp(t)≥1+t and
Δ ≥ (1+1/q)Y(1)−(1+1/p)Ȳ(1) (the same starting point as BRIDGE
(9)'s derivation):

    Δ ≥ Ȳ(1)[(1+1/q)(1+I/p+T)−(1+1/p)]
      = Ȳ(1)[1/q−1/p+(1+1/q)(I/p+T)]
      = (Ȳ(1)/p)[r+(1+1/q)(I+pT)]
      = barX[r+(1+1/q)(I+pT)],

using r=p/q−1=(p−q)/q so r/p=(p−q)/(pq)=1/q−1/p, and
barX=Ȳ(1)/p. ✓ exactly the note's display. The original BRIDGE (9)
is recovered by dropping pT (since pT≥0); the note's version is
strictly stronger.

## 4. live_gap.py and verify_live_gap.py — verified

**Replacement target.** `strengthen(source,n)` replaces
`dd(md(J,J),{2*n}*P)` (which computes J²/(2nP) in fixed-point,
i.e. the old J²/(2Np) term) with

    md(U+dd(U,qhi), md(dd(md(J,J),{2*m}*P), U+dd(2*J,{3*m}*P)))

where m=n−2. The assert `source.count(old)==2` targets the Python
and C++ copies of the same term in the integral RHS
(`rhs=md(base,r+dd(md(J,J),…*P))` pattern, introduced upstream by
the verify_*_price.py chain). ✓

**Exact-arithmetic decode.** Ignoring floor division, the new
expression evaluates to

    (1+U/qhi) · [J²/(2mP) + J³/(3m²P²)]

which after division by U (as in `F(eval(expr),U)`) equals

    (1+U/qhi) · [J²/(2mPU) + J³/(3m²P²U)].

The test's `exact` = (1+F(U,qhi))·F(P,U)·m·(x²/2+x³/3) with
x=J/(mP) expands to the identical rational. Verified
symbolically with exact Fractions on all sampled grid points. ✓
This is precisely (1+1/q_hi)·pT_lower in the note's scaling
(P=p·U, J=J·U, qhi=q·U).

**Rounding directions.** All operations use floor division
(`md`=x*y//U, `dd`=x*U//y), so the computed value is ≤ the exact
rational. The note states "J lower, P=p upper, qhi=q upper and
downward products and quotients":
- J lower: `J=max(0,md(p,k)−L)` with p=box-lo price, k=box-lo k',
  L=box-hi L, so J_code ≤ pk'−L = J_true. ✓
- P upper: P is the box-hi price. ✓
- qhi upper: `qhi=du(P,U+r)` = ceil(P·U/(U+r)) with P=box-hi price
  and r=box-lo r; since q=p/(1+r), qhi ≥ q. Then U+dd(U,qhi)
  lower-bounds (1+1/q) because qhi≥q ⇒ U/qhi≤U/q and dd rounds
  down. ✓ (qhi is defined at startup_independent.py:43 /
  startup_check.cpp:82.)
- Every substitution and every rounding makes the result smaller,
  which is conservative for a lower bound appearing on the RHS of
  a ≥ inequality. ✓

**Strengthening check.** Over the full verify_live_gap.py grid
(n∈{124,128}, P∈{800000001, 20000000003, 43000000000},
qhi∈{P//5,P−1,P}, j∈[0,164)), the new expression is ≥ the old one
everywhere, with minimum ratio 1.039474. The improvement comes
from m<n (smaller denominator), the (1+U/qhi)≥1 factor, and the
nonnegative cubic term. ✓

**Regression test.** `python3 -B verify_live_gap.py` → `PASS 2952`.
The test asserts 0 ≤ F(eval(expr),U) ≤ exact on 2·3·3·164 = 2952
cases, confirming the fixed-point computation never exceeds the
exact rational lower bound. The P values correspond to p∈{0.8,20,43}
(the BRIDGE §6 box 0.8≤p≤43) and j/100∈[0,1.63) covers J/p≤k'≤1.63
(BRIDGE §6). ✓

## 5. Objections (all non-blocking; no mathematical error found)

**O1. verify_live_gap.py does not cover n=120.** The regression
tests only n∈{124,128}, but verify_117.py:195 calls
`charge(source,120)` (and then `boost(...,120)` from
projected_mass.py). The n=120 instance of the same replacement is
therefore not covered by the rational regression. The mathematical
structure is n-independent (only m=n−2 enters), so this is a test
coverage gap, not a correctness issue — but adding n=120 to the
test loop would close it.

**O2. The l≥1 premise is asserted without proof.** LIVE_GAP.md
states "The contact d=1+L is at cost c_l with l≥1" without
justifying why d cannot be the first cost c₀. The justification
(level 1 is the activation level, the canonical prefix vanishes
through it, and d>1) is implicit in BRIDGE §1/§5 but not stated in
the note. A reader comparing against FINITE_GAP (which only claimed
d is "a cost level") cannot reconstruct why one more interval is
excludable.

**O3. The note does not mention verify_117.py or projected_mass.py.**
LIVE_GAP.md says only "Run python3 -B verify_live_gap.py for a
rational regression." It does not mention that `strengthen` is
also wired into verify_117.py (n=120) and that projected_mass.py's
`strengthen` subsequently pattern-matches on the inner subexpression
`md(dd(md(J,J),{2*m}*P),U+dd(2*J,{3*m}*P))` produced by live_gap.py
(projected_mass.py:5). The composition order
`boost(charge(source,120),120)` in verify_117.py:195 means
projected_mass depends on live_gap's exact output format; this
coupling is undocumented in LIVE_GAP.md.

## Dependencies accepted as cited (not re-derived here)

BRIDGE (1) and (9) and the §1 definitions of P₀, P, G; the §5
startup parameterization (L, k, q, r, J, S); the §6 box bounds
(0.8≤p≤43, k'≤1.63); the slope structure of P₀ between cost atoms
(also independently confirmed in FINITE_GAP_REVIEW §1.1); the
qhi=du(P,U+r) definition and its upper-bound direction; the
downstream wiring of `charge` into verify_117/121/125 (grep
confirmed only; the full transformation chain from
verify_mean_gap.py was not replayed per instruction).

## Reproduction

- `python3 -B verify_live_gap.py` (0.1s): `PASS 2952`.
- Numerical checks (§2): all 0 failures (scripts inline in review
  trajectory, seeds fixed).
- Old-vs-new ratio check: min 1.039474 over the full grid.
- Not re-run (per instruction): the startup integral replay, the
  C++ compile chain, and the full verify_117/121/125 execs.
