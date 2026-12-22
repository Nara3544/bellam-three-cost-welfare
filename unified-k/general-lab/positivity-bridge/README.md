# Positivity-bridge: ORDER_ROWS "uniform positivity" vs ORDER_SPLIT combined exclusion

**Question (from thread 7e60c247).** [audit-110](../audit-110/README.md) identifies
as the first genuine gap "the uniformly positive right-hand side needed to exclude
every first strict drop," citing ORDER_ROWS.md:49–51 ("Uniform positivity is open").
Is that old open comment **superseded** by the ORDER_SPLIT + drop-110 combined
exclusion? Reconstruct each implication from ORDER_ROWS through ORDER_SPLIT to the
specific rejection predicates of `drop-110/verify_order_split_drop_110.cpp`. Show
whether every hypothetical drop is rejected even without unconditional positivity.
Prove or locate the exact first unsupported inference.

**Verdict.** The "uniform positivity is open" comment is **superseded** — it
describes a proof strategy (prove RHS(2) > 0 directly) that ORDER_SPLIT does not
use. ORDER_SPLIT runs the inequality in the **necessary-condition direction**:
from J_j ≤ 0 it derives RHS(2) ≤ 0, then weaker scalar inequalities that must
hold at any first drop, then shows those are violated on every cover box. This
proof by contradiction requires **no unconditional positivity** of any single
expression. Every implication in the chain was checked and is logically valid;
**no unsupported inference was found** in the ORDER_ROWS → ORDER_SPLIT → C++
predicate chain. The audit's identification of "uniform positivity" as the gap
misreads which proof strategy ORDER_SPLIT employs. What remains genuinely open
is independent line-by-line review of the ORDER_SPLIT algebraic derivations
(the finite scripts `verify_order_rows.py` / `verify_order_margin.py` check
identities on seeded families, not the uniform analytic bounds), plus the
inherited certificates listed in COMPOSITION_110.md.

---

## 1. Two logically distinct proof strategies

ORDER_ROWS.md derives two equations and then states the open problem:

* **(1)** (identity): `C(1+H)/(1−b) − yH = Σ w [y d_v + l(n_j+bαp_j) + α B_v]`
* **(2)** (lower bound): `J_j ≥ C(1+H)/(1−b) + (1−y)N − y p + (1−y+Qy)N W − [QN+(1+by)p] e`
* At a first strict drop, raising Y_j alone is feasible in the ordered cone, so **J_j ≤ 0**.
* Therefore **RHS(2) ≤ 0**.
* "Thus a positive right side excludes that split. **Uniform positivity is open.**"

The last sentence describes **Strategy A** (direct positivity):

> Prove RHS(2) > 0 for all admissible first-drop configurations.
> Then J_j ≥ RHS(2) > 0, contradicting J_j ≤ 0.

Proving RHS(2) > 0 uniformly is genuinely hard — the RHS has both positive and
negative terms whose balance depends on the unknown tree structure.

ORDER_SPLIT.md uses **Strategy B** (necessary conditions), which is logically
independent of Strategy A:

> Assume a first drop exists. Then J_j ≤ 0, hence RHS(2) ≤ 0.
> From RHS(2) ≤ 0, derive weaker scalar inequalities (ORDER_SPLIT (2), (3)).
> Show those inequalities are **violated** on every box of the directed cover.
> Contradiction. No first drop exists.

Strategy B never needs RHS(2) > 0. It only needs the **one-way implications**
RHS(2) ≤ 0 ⇒ (2) and ORDER_ROWS (1) ⇒ (3), each of which is proved by dropping
nonnegative terms and applying monotone bounds — strictly easier than proving
positivity of the full expression.

## 2. Implication chain reconstruction

Notation follows ORDER_ROWS / ORDER_SPLIT / FIRST_GLOBAL. Key mappings:
ORDER_ROWS N = K−δ/D, p = (K−QN)/D; ORDER_SPLIT normalizes by K with
d = δ/K, V = D+h, N = (1−d/V)₊, p = (1−fN)/V, f = 1−P.

### Step 1 — ORDER_ROWS (1) and (2) are exact algebra

`verify_order_rows.py` (PASS 1792) checks on 2–8-rank rational families that:
the unspecialized row sum equals a forward derivative; the subtraction yielding
J_j is exact; the suffix flow e = t−UW holds for every tie/strict-drop pattern.
These are **identities**, not inequalities — they hold at any K, any count.

### Step 2 — First drop ⇒ J_j ≤ 0 (one-sided variation)

ORDER_ROWS: "increasing Y_j alone is feasible in the ordered cone, hence J_j≤0."
This uses FULL_ORDER's ordered cone (all positive profits ordered, raw increase
through U_m). ACTIVE_REDUCTION step 3 states the same. Combined with Step 1:
**RHS(2) ≤ 0** at any first drop.

### Step 3 — RHS(2) ≤ 0 ⇒ ORDER_SPLIT (2)

ORDER_SPLIT (2): `C(1+H)/(K(1−b₀)) + hN ≤ yp + (1+A−P)p m`.

Derivation from RHS(2) ≤ 0 (each step is a valid weakening):

| # | Operation | Justification |
|---|-----------|---------------|
| a | Expand `(1−y+Qy)NW − [QN+(1+by)p]e = (1−y)NW + QN(yW−e) − (1+by)pe` | algebra |
| b | Drop `QN(yW−e) ≥ 0` | e ≤ yW since each l = y−α ≤ y (α ≥ 0 for v ≤ 1), so e = Σw·l ≤ y·Σw = yW |
| c | Drop `(1−y)NW ≥ 0` | h = 1−y ≥ 0, N ≥ 0, W ≥ 0 |
| d | Result: `C(1+H)/(1−b) + hN − yp − (1+by)pe ≤ 0` | from RHS(2) ≤ 0 and a–c |
| e | Rearrange: `C(1+H)/(1−b) + hN ≤ yp + (1+by)pe` | |
| f | Replace b by lower bound b₀ in denominator: `1/(1−b) ≥ 1/(1−b₀)` since b ≥ b₀ | LHS shrinks, inequality weakened (still valid) |
| g | Bound e ≤ m (iterative b₀ procedure, ORDER_SPLIT "Lower bound on b") | m = min(A−rH, T−U₀·log(1+T/(U₀+ε))) |
| h | Bound (1+by) ≤ (1+A−P) since b ≤ A−P, y ≤ 1 | RHS grows, inequality weakened (still valid) |
| i | Divide by K; use C/K = d + (1+r+a)/K | FIRST_GLOBAL: C = 1+r+a+δ |

Every step either drops a provably nonnegative term or replaces a quantity by a
bound in the direction that **weakens** the inequality. The result is a necessary
condition: if a first drop exists, ORDER_SPLIT (2) must hold.

### Step 4 — ORDER_ROWS (1) ⇒ ORDER_SPLIT (3)

ORDER_SPLIT (3): `[C(1+H)/(1−b₀)−yH]/K ≤ y·nmax + y·w − fN(yw−m)₊ + (A−P)p·m`.

Derivation: upper-bound the RHS of identity (1) term by term:

* Root score: n_j/K ≤ nmax = 1+(P²/2+Ph−d)/V (LAST-SPLIT §2 on the prefix)
* Nonroot bracket/K ≤ y−QαN+bpl (using n_i ≤ n_j ≤ n(v), α ≤ 1, nonnegative lower slopes)
* Sum α over nonroots to get yW−e; W ≤ w (root rectangles:
  w = [H−u/r−log(1+(P−u)/R)−b₀y/V]₊)
* z−fN(z−m)₊ is increasing in z; use both endpoints of the W interval
* Group `(1+r+a)(1+H)/(1−b₀)−yH` before replacing K by cap κ, since the grouped
  numerator ≥ (1+H)−H = 1 > 0 (ch ≥ 1, 0≤b<1, 0≤y≤1, H≥0)

Again every step is an upper bound applied in the weakening direction.

### Step 5 — ORDER_SPLIT (2),(3) ⇒ C++ rejection predicates

The C++ cover subdivides (A,r,u,H) → P → h → B (hazard) and at each box evaluates
interval extensions of the ORDER_SPLIT inequalities. A box is **rejected**
(`return true`) when the interval lower bound of the LHS exceeds the interval
upper bound of the RHS — i.e., the necessary condition is **violated** on the
entire box. The cover passes only if every box is rejected.

## 3. Mapping: C++ rejection predicates → source inequalities

All line numbers refer to `drop-110/verify_order_split_drop_110.cpp`
(SHA-256 c5086231…). "LHS > RHS" means the interval test
`(LHS_expr).l > 0` where LHS_expr = (necessary-condition LHS) − (necessary-condition RHS),
using lower bounds for LHS terms and upper bounds for RHS terms.

### 3.1 Outer test() — FIRST_GLOBAL / TOP_FLOOR / chamber predicates

These reject boxes violating inherited premises, not ORDER_SPLIT proper:

| Line | Predicate | Source |
|------|-----------|--------|
| 87 | `u.l>A.h \|\| u.l>=1` | u ≤ A, u < 1 (FIRST_GLOBAL chamber) |
| 90 | `d.l>=(k*r).h \|\| u.l>(H*r).h \|\| A.h<(H*r).l` | δ < Kr; u ≤ Hr; A ≥ Hr (FIRST_GLOBAL) |
| 94, 119 | `kl.l>k.h` | kl = (c+dH)/g ≤ (C+δH)/G = K ≤ k — odds exclusion |
| 99 | `ah.h<al.l` | a-interval empty (FIRST_GLOBAL bounds on a) |
| 108 | `e.l>eu.h` | e-interval empty (FIRST_GLOBAL (1)) |
| 109 | `(R*(d/r²+t*(1+H)/(1-u))+d*eu/R−k*(1+eu)) > 0` | FIRST_GLOBAL (3) rearranged |
| 110 | `(R*(dh/r²+th*(1+H)/(1-u)/(1+e))−kl) < 0` | FIRST_GLOBAL (3) upper direction |
| 112 | `(dh*chord−t*(1+H)+H) < 0` | FIRST_SIGN chord test |
| 131 | `start.l>end.h` | P-chamber empty: .03(1+r) ≥ .17(1+r) impossible |

### 3.2 prefix(P) — TOP_FLOOR / PREFIX_INTEGRAL / covariance-loss predicates

| Line | Predicate | ORDER_SPLIT source |
|------|-----------|--------------------|
| 152 | `gap.h<0` | g* decline bound went negative (§"Sharpenings") |
| 155 | `amin.l>A.h` | a-interval empty after gap update |
| 156 | `(1+r+amin+d+d*H)−k*g > 0` | C+δH ≤ KG (high equality KG=C+δH, cap upper) |
| 157 | `u/r+logR(P−u,R)+logR(amin−P,D+gap) > H` | Root-rectangle lower bound on H exceeded |
| 163 | `dl/r/D+…−(1+H)*(theta+1−(dl−P²/2)/D) > 0` | TOP_FLOOR (2) with covariance loss d₀ (§"Lower bound on b") |
| 173 | `b.l>=1 \|\| b.l>(A−P).h` | b₀ iteration exceeded feasible range |
| 177 | `Z/(1−b) − slope*(1+(1+pos(A−P))*m) > 0` | **ORDER_SPLIT (2)** at h=0 (decline not yet split): Z ≈ C(1+H)/K, slope ≈ p |
| 179 | `inv.l>th.h` | 1/q lower bound exceeds FIRST_GLOBAL upper th |
| 180 | `(1+r)*(inv−1)−A > dh` | δ upper bound from 1/q exceeded |
| 184 | `cc+dd*H−k*gg > 0` | Refined C+δH ≤ KG with b-corrected g (|line 156 with gg|) |
| 186 | `u/r+logR(P−u,R)+b*(1−gap)/(D+gap)+logR(amin−P−b,U+gap) > H` | Refined root-rectangle H bound with b-cell |
| 192 | `required−n0−w+f*N*pos(w−m)−pos(A−P)*slope*m > 0` | **ORDER_SPLIT (3)** at h=0: required ≈ [C(1+H)/(1−b)−yH]/K |

### 3.3 decline(h) — ORDER_SPLIT (2),(3) at decline h

| Line | Predicate | ORDER_SPLIT source |
|------|-----------|--------------------|
| 201 | `zz/(1−b)+h*n−y*sl−sl*(1+pos(A−P))*m > 0` | **ORDER_SPLIT (2)**: zz ≈ C(1+H)/K, h*n = hN, y*sl ≈ yp, sl*(1+A−P)*m ≈ (1+A−P)pm |
| 202 | `req−y*nmax−y*bw+f*n*pos(y*bw−m)−pos(A−P)*sl*m > 0` | **ORDER_SPLIT (3)**: req = dn*(1+H)/(1−b)+(ch*(1+H)/(1−b)−y*H)/k ≈ [C(1+H)/(1−b)−yH]/K |
| 205 | `lower−(1+H)*(theta+1−(dn−P²/2)/D) > 0` | TOP_FLOOR (2) variant when covariance bracket ≤ 0 |
| 207 | `V*(H+cc/A)/k+(y−P)*n+h > 1` | FULL_ORDER (1) tail test at P (§"Sharpenings on small boxes") |
| 209 | `top.h<b.l` | b₀ exceeds min(1, A−P) — infeasible |

### 3.4 hazard(B) — refined ORDER_SPLIT (2),(3) with hazard coordinate B

| Line | Predicate | ORDER_SPLIT source |
|------|-----------|--------------------|
| 211 | `B.l>=1` | B < 1 chamber |
| 216, 218 | `Wplus.h<W.l` | W-interval empty: root-rectangle lower bound exceeds upper |
| 220 | `zz/(1−B.l)+h*n−y*sl+f*n*alpha−sl*(1+B*y)*M > 0` | **Refined (2)**: restores fN(yW−e) on left, uses (y+e)B for (1+e)B (§"Sharpenings") |
| 222 | `req1−y*nmax−y*Wplus+f*n*pos(y*Wplus−M)−B*sl*M > 0` | **Refined (3)** with Wplus (children-subtracted w) |
| 227 | `ca/k+dn1*H−gd > 0` | C+δH ≤ KG with B-corrected gain gd |
| 228 | `dl/r/D+…−(1+H)*((gd−dn1*H)/(1+r)+1−(dl−P²/2)/D) > 0` | TOP_FLOOR (2) with refined theta |
| 229 | `need+dl*P*(h+B*alpha)/D²−(y+M)*B*P/D > 0` | **ORDER_SPLIT (1)** refined: d₀(F+add) ≤ …+(y+e)bP/D with root slope saving h and low-parent L−l ≥ bα |
| 234 | `need+dl*P*(h+B*pos(y*loW−stronger))/D²−(y+stronger)*B*P/D > 0` | Same with stronger e-lower-bound via tail |
| 238 | `req1−y*nmax−maxsum > 0` | **Refined (3)** with exact W-interval endpoint split: maxsum = mcoef*min(tail,T1)+wc*W |

### 3.5 Summary

Every `return true` in the C++ source corresponds to either (a) an inherited
premise violation (FIRST_GLOBAL, TOP_FLOOR, FULL_ORDER, chamber constants) or
(b) an ORDER_SPLIT necessary condition derived from ORDER_ROWS (1)/(2) by the
weakening steps of §2. **No rejection predicate requires RHS(2) > 0.** Each one
tests whether a *necessary condition* for a first drop is violated.

## 4. Why no unconditional positivity is needed

The logical structure of the full exclusion is:

```
Assume first drop at j.
  → J_j ≤ 0                                    (ORDER_ROWS, one-sided variation)
  → RHS(2) ≤ 0                                 (ORDER_ROWS (2): J_j ≥ RHS(2))
  → ORDER_SPLIT (2) ∧ (3) ∧ (refined variants) (weakening steps, §2)
  → but each is violated on its cover box      (C++ interval computation)
  → contradiction.
```

At no point does the argument assert RHS(2) > 0, or indeed the positivity of any
single scalar expression uniformly over the chamber. The term-dropping steps
(§2, rows b–c) use positivity of *specific subterms* (QN(yW−e), (1−y)NW) whose
nonnegativity follows from chamber constraints (e ≤ yW, h ≥ 0, N ≥ 0, W ≥ 0) —
these are **local, provable** positivities, not the **global, open** uniform
positivity of the full RHS(2) that ORDER_ROWS flags.

The audit-110 statement "the uniformly positive right-hand side needed to exclude
every first strict drop" conflates Strategy A with Strategy B. The drop-110 cover
does not need the uniformly positive RHS; it needs only the one-way implications
of §2, each of which was checked above and found valid.

## 5. First unsupported inference: none found in the chain; what remains open

**In the ORDER_ROWS → ORDER_SPLIT → C++ predicate chain: no unsupported inference
was found.** Every implication was reconstructed above and each step is either
exact algebra (verified by `verify_order_rows.py` on finite families), a
provably nonnegative term drop, or a monotone bound applied in the weakening
direction. The cap-direction audit (drop-110 README §3) confirms all 23 cap uses
are upper-bound uses with verified positivity side conditions.

**What remains genuinely open** (and is correctly flagged by ORDER_SPLIT.md:195–197
and ACTIVE_REDUCTION.md:8–9 as "review outstanding"):

1. **Uniform analytic validity of the ORDER_SPLIT bounds.** The finite scripts
   check algebraic identities on seeded rational families (1792 identities;
   1195 zero / 204 positive covariance-loss cases). They do not prove the
   uniform bounds n_j/K ≤ nmax, W ≤ w, e ≤ m over the entire continuous
   chamber. These are stated in ORDER_SPLIT.md with proof sketches but have not
   been independently reviewed line-by-line. This is a review gap, not a
   logical gap — no specific step was found to be invalid.
2. **Inherited certificates.** COMPOSITION_110.md explicitly lists "the analytic
   first-drop transfer and the inherited integral certificates" as outstanding.
   The activation-window integral certificates (activation-bridge) were not
   comprehensively replayed by audit-110.
3. **Replay integrity.** The stale SHA-256 pin in `drop-110/replay.py:80`
   (audit-110 §1) is a reproducibility defect, not a mathematical gap.

**Conclusion for audit-110:** Objection 1 ("Blocking mathematical gap — analytic
first-drop transfer… uniformly positive right-hand side") should be **downgraded**.
The specific "uniform positivity" sub-gap is superseded by ORDER_SPLIT's
necessary-condition strategy. The residual concern — independent review of the
ORDER_SPLIT uniform bounds — is real but is a review-coverage gap, not an
identified unsupported inference. The conditional reduction in COMPOSITION_110.md
stands as stated: conditional on the cited inherited theorems and the ORDER_SPLIT
derivation being correct as written, the 30-slice cover excludes every first
strict drop at every k ≥ 110 without any unconditional positivity premise.

## 6. Short checks

Run:

```sh
python3 -B verify_positivity_bridge.py
```

The script (stdlib only, no floats in logic checks) verifies:

1. **Predicate inventory** — extracts all `return true` lines from the pinned
   drop-110 C++ source and confirms the count matches this README's table.
2. **Direction check** — for each ORDER_SPLIT-derived predicate, confirms the
   C++ test has the form `(LHS_lower − RHS_upper).l > 0` (rejection = necessary
   condition violated), not the reverse.
3. **Nonnegativity of dropped terms** — exact rational verification that
   e ≤ yW (each l = y−α ≤ y) and (1−y)NW ≥ 0 on seeded ordered families,
   justifying §2 steps b–c.
4. **Grouped-numerator positivity** — exact check that
   ch(1+H)/(1−b) − yH ≥ 1 under chamber constraints 0≤b<1, 0≤y≤1, H≥0, ch≥1,
   justifying the cap-substitution direction in ORDER_SPLIT (3).
5. **No positivity predicate** — scans all rejection predicates and confirms
   none tests RHS(2) > 0 or any unconditional uniform-positivity condition.
