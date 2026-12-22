# Independent review of JOINT_RECIPROCAL.md, joint_reciprocal.py and verify_joint_reciprocal.py

**Verdict.** No mathematical error found in the joint reciprocal bound, the bin
proof, the B multiplication, or the insertion into /tmp/mix110.cpp and
/tmp/mix110.py. Both reciprocal bounds are used with the correct roles
(weighted j at coefficient A=5−4c, full j₀ at coefficient 4+4c, one full
hazard charge −4a); the per-rank inequality and its summation were re-derived
independently and confirmed on 19,932 random feasible instances;
verify_joint_reciprocal.py passes all 350+400+450 exact rational bins and an
independent re-implementation of the bin logic also passes; strengthen()
round-trips byte-identically against both mix110 artifacts. Five
documentation/robustness objections are recorded (§6); the most substantive
are O1 (the V_i definition line is written with raw z_j where the proof
requires the weighted w_j) and O2 (α≤1 is load-bearing for the α≥λ case but
is neither cited nor guarded).

## Scope and method

Reviewed: JOINT_RECIPROCAL.md, joint_reciprocal.py, verify_joint_reciprocal.py
against HARMONIC.md, DUAL_GAP.md, OVERLAP.md (with DUAL_GAP_REVIEW.md for
established facts) and /tmp/mix110.cpp, /tmp/mix110.py. All algebra
re-derived; all constants recomputed in exact Fraction arithmetic; the
fixed-point rounding chain simulated; the summation step tested on 19,932
random feasible configurations; the per-rank inequality tested on a fine grid
(4001 α-values × 400 u-values per row) over the true feasible region; the
generator round-trip tested byte-wise. Helper semantics as established in
DUAL_GAP_REVIEW.md: mu=mul-up, md=mul-down, du=div-up, dd=div-down, U=10⁹.
Per instruction I did not run the full mix110 replay (long run); the band
results remain unverified by me.

## 1. Use of both reciprocal bounds — verified

1. **Roles.** DUAL_GAP.md defines j as the floor on Σw'_i/V_i (weighted). The
   base code pairs j with budget=haz−debit (weighted, debited hazard) in
   `mass=dd(R0+md(B,dd(md(budget,j),budget-j)),B-R0)`, and j₀ with t=haz
   (full) in `w=dd(md(t,j0),t-j0)` behind the guard `if(t<=j0)`. This
   confirms the doc's assignments: j = weighted reciprocal floor, j₀ = full
   reciprocal floor, haz = full ceiling on Σz_i/r_i, budget = debited
   weighted ceiling. ✓
2. **Pre-triangle floors.** `rawScore=j, alphaMin=lam` is inserted before the
   lam-boost block and before `j+=md(dd(lam,U-lam),…)` (the older triangle),
   so rawScore is exactly the pre-triangle weighted floor the doc requires;
   j₀ is computed from box quantities only (z, rawJ), independent of the
   older trials. ✓
3. **Per-rank step.** With u=ℓ_i/V_i, multiplying
   α/u+4/(1−u) ≥ Aα+4+4c+A·1.55·.07(λ−α)₊/(1−λ) by z_i/V_i gives
   LHS = w_i/ℓ_i+4z_i/(V_i−ℓ_i) ≤ w_i/ℓ_i+4z_i/r_i (using ℓ_i+r_i≤V_i) and
   RHS = A·w_i/V_i+(4+4c)·z_i/V_i+A·1.55·.07·e_i/((1−λ)V_i). Re-derived
   symbolically; the two floors enter as separate terms through this exact
   algebra, not as a double count of one sum. ✓
4. **Summation.** ΣRHS·(z_i/V_i) ≤ Σw_i/ℓ_i+4Σz_i/r_i ≤ Σw_i/ℓ_i+4a.
   Substituting Σw_i/V_i ≥ j+1.55(λf²/2−fe)/(1−λ) (DUAL_GAP §2 at the row's
   own λ) and Σz_i/V_i ≥ j₀, the .07-term pays the fe-deficit because f≤.07
   and V_i≤1: A·1.55·e(.07−f)/(1−λ) ≥ 0. Result:
   Σw_i/ℓ_i ≥ A[j+1.55λf²/(2(1−λ))]+(4+4c)j₀−4a, with a single full hazard
   charge (coefficient 4, once). Confirmed on 19,932 random feasible
   instances (α∈[.15,1], ℓ+r≤V≤min(1,1−Z+u), u≤d(α) for α<λ): zero
   violations. ✓

## 2. Bin proof (verify_joint_reciprocal.py) — verified

1. **d formula.** The frozen recursion Bα≥K(1−1/(Sℓ)) (DUAL_GAP_REVIEW §1.8)
   gives ℓ≤1/[S(1−Bα/K)]; with α≤h, B≤5.1, K≥4.037, S≥S_min, V_i≥V_min:
   u=ℓ/V_i ≤ d=1/[S_min·V_min·(1−5.1h/4.037)]. Every substitution direction
   is conservative; the checker uses hi for h and the row's S_min, V_min. ✓
2. **Monotonicity in α.** The residual
   R(α,u)=α/u+4/(1−u)−Aα−4−4c−A·1.55·.07(λ−α)/(1−λ) has
   ∂R/∂α=1/u−A+A·1.55·.07/(1−λ) ≥ 0 whenever u≤1/A; the per-bin assert
   A·d≤1 gives u≤d≤1/A, so the worst α in [g,h] is g and the checker
   substitutes lo. ✓
3. **Minimum over u.** φ(u)=g/u+4/(1−u) is convex with critical point
   u*=√g/(2+√g); u*≥d ⟺ 4d²≤g(1−d)². The checker's branch condition and
   both branch values match exactly: g/d+4/(1−d) at u=d, else (√g+2)² via
   lo+4+4·isqrt(i·10¹⁵)/10⁹ with isqrt rounding down (a lower bound, the
   safe direction). The d≥1 case is unreachable because A≥3.28 and the
   assert A·d≤1 forces d≤0.305. ✓
4. **α≥λ case.** (λ−α)₊=0 and φ≥(√α+2)² by Cauchy;
   (√α+2)²≥Aα+4+4c ⟺ √α≥(1−c)α+c, which holds on [λ,1] because
   h(α)=√α−(1−c)α−c is concave with h(λ)≥0 (asserted as (1−c)²λ≥c²; true for
   all three rows: .174050≥.168100, .185020≥.176400, .194940≥.184900) and
   h(1)=0. This requires α≤1 (h′(1)=c−½<0) — see O2. ✓
5. **Execution.** `python3 -B verify_joint_reciprocal.py` (run from
   teamB_localization) prints PASS with bin counts 350, 400, 450 — exactly
   the doc's claim. An independent re-implementation of the bin logic
   (different code path) also passes all 1200 bins, and a fine grid over the
   true feasible region shows zero violations with minimum margin
   2.8·10⁻⁵. ✓
6. **Load-bearing constraint.** Without the frozen-score bound u≤d(α) the
   per-rank inequality fails for α<λ (confirmed numerically: instances with
   u>d(α) violate it). The bin proof is essential, not decorative, and the
   doc correctly names the frozen inequality as its source. ✓

## 3. Multiplying B — verified

With w_i=α_iz_i=(n_i/B)(gain_i/D) and ℓ_i=L_i/D, the claim's left side
Σw_i/ℓ_i = (1/B)Σn_i·gain_i/L_i = W/B is the first-level weighted score per
B. The insertion `dd(rp+md(B,mix)+bonus, B-rp)` multiplies by B exactly once
(`md(B,mix)`), restoring W — the same slot, shape and units as the
pre-existing first-level term `md(B,dd(md(budget,j),budget-j))` on the line
above. mix and that term are both per-B normalized dimensionless bounds, so
the substitution is unit-consistent. ✓

## 4. Circularity — none introduced

- Every input to the new blocks (s, B, alphaMin, rat, mu(P,K)−l, frac,
  rawScore, j0, haz, rp) is computed before the first mass update; none
  reads mass, box_mass, box_x or box_w.
- The second-level term bonus is computed once, before the pre-existing
  rp-based mass update, from E=mu(P,K)−l−mass₁ (the step-1 mass floor), and
  is reused unchanged — matching the doc's "second-level term continues to
  use the old mass floor". The new blocks never recompute it from the new
  mass.
- mass only increases via max; E is recomputed after the blocks; the
  propagated `box_mass=max(low_mass,mass)` is a lower bound inherited by
  child boxes (sound direction). The new estimate takes the maximum with the
  previous estimate, as the doc states. ✓

## 5. Guards, constants, rounding — verified

| Doc | Code guard | Checker |
|---|---|---|
| S min 26/27/28 | `s>=26*U` etc. | `check(26,…)` etc. |
| V min .67/.68/.70 | `mu(P,K)-l<=md(s,330000000/320000000/300000000)` | `V=F(67,100)/F(68,100)/F(70,100)` |
| c .41/.42/.43 | mix coefficients 336/564, 332/568, 328/572 (=A·100, (4+4c)·100) | `c=F(41,100)` etc. |
| λ .50/.55/.60 | `dd(500000000/550000000/600000000, U-…)` | `target=500/550/600` |
| α≥.15 | `alphaMin>=150000000` | `amin=150` |
| Z≥.22 | `rat>=220000000` | (precondition of the 1.55 step) |
| f≤.07 | `fjoint=min(frac,70000000)` | `frac=F(7,100)` fixed |

- **V_min guard.** With C=(S+K)y and D=Sy (SECOND_LAYER.md notation),
  J/S=z/D exactly, so V_i≥1−z/D=1−J/S; the guard uses upper J=mu(P,K)−l and
  lower S=s with md rounding down (stricter), giving
  V_i≥1−J_up/S_lo≥V_min. ✓
- **rat.** rat=(1+4.037/S)/B=(S+4.037)/(SB) ≤ (S+K)/(SB)=Z/D, so rat bounds
  Z below; rat≥.22 gives b=1−Z/D≤.78, the precondition for the 1.55
  sharpening. ✓
- **1.55 constant.** Mean denominator b+h/(3c)−h/3 ≤ .78+.07·(2λ−1)/(3(1−λ))
  ≤ .78+.07/6 for λ≤.60 (coefficient increasing in λ, equal to 1/6 at
  λ=.60); 1/(.78+.07/6)²=1.595568>1.55. ✓
- **α floor.** alphaMin=lam=(4.037/B)·l/(1+l) is OVERLAP's per-rank α floor
  (n_i≥KL/(1+L)); the guard matches the checker's amin=150. ✓
- **f cap.** fjoint=min(frac,.07) is a valid lower bound on m/D in both
  regimes (frac≤.07: fjoint=frac≤m/D; frac>.07: .07<frac≤m/D) and is ≤.07,
  so the .07-payment covers the f-deficit. ✓
- **Rounding.** The trialJ chain dd→md→md→//2 rounds down at every step;
  mix=(…)//100−4·haz rounds down and subtracts haz rounded up (lg=logone is
  an upper log, −md(lg,lg)/224 subtracts less, cu rounds up). Simulated:
  trialJ≤exact and mix≤exact for all rows and frac∈{0,.01,.05,.07}. C++ /2,
  /100 and Python //2, //100 agree on nonnegative operands. ✓
- **Generator consistency.** verify_joint_reciprocal.py imports ROWS from
  joint_reciprocal.py (single source of truth for the row table). Stripping
  the rawScore line and the three row blocks from /tmp/mix110.py and
  /tmp/mix110.cpp and re-running strengthen() reproduces both files
  byte-identically; `g++ -std=c++17 -fsyntax-only` accepts mix110.cpp and
  `python3 -m py_compile` accepts mix110.py. ✓

## 6. Objections

**O1. The V_i definition line uses raw gains where the proof needs weighted
scores.** JOINT_RECIPROCAL.md defines "V_i=1−Σz_j+Σ_{j<i}z_j" with z_i the
raw live gain divided by D, i.e. V_i=1−Σ_{j≥i}z_j. The proof below uses
"V_i≤1−Z+Σ_{j<i}w_j" (weighted), and ℓ_i+r_i≤V_i follows from
HARMONIC/DUAL_GAP only for the weighted form (their bound is
ℓ_i+r_i≤1−Z+u_i=1−Σ_{j≥i}w_j). Read literally the definition line asserts a
stronger premise than the reference documents provide; read as a typo for
w_j everything is consistent. The proof text itself is correct — only the
definition line should be fixed (or replaced by DUAL_GAP's
min-of-two-candidates definition).

**O2. α≤1 is load-bearing but uncited and unguarded.** The α≥λ case needs
√α≥(1−c)α+c on [λ,1]; since h(1)=0 and h′(1)=c−½<0, it fails for α>1, so
α_i≤1 is essential. It also underlies the full-weight product comparison
(z_i≥w_i) behind j₀. The fact holds in the model (n_v≤K+1 per
BLOCK_TRANSFER.md and GAP_CONTACT.md, with B≥1+K per SECOND_LAYER.md, giving
α_i=n_i/B≤1), but the doc states "α≤1" with no citation and no code guard
checks it; if the model ever admitted n_i>B the α≥λ case would fail
silently. Recommend citing n_v≤K+1 and B≥1+K.

**O3. "Σz_i/V_i ≥ j₀" is asserted in one line.** The weighted analogue (j
floors Σw_i/V_i) is derived in DUAL_GAP.md; the full analogue against the
refined V_i is not derived in any reference document. The transfer needs
(a) V_i≤1−Z+u_i (true, first candidate) to lie below the coarse bound
underlying j₀'s telescoping, and (b) α≤1 for the full-weight product step.
The base code's pre-existing (haz,j₀) pairing suggests the full application
was already established, but the doc should state the direction argument, as
DUAL_GAP.md implicitly does for j.

**O4. "a" terminology clashes with DUAL_GAP.md.** DUAL_GAP.md calls a "the
upper budget on Σw'_i/r_i" (weighted), while JOINT_RECIPROCAL.md uses a as
the full ceiling on Σz_i/r_i. Both are true in HARMONIC.md (a bounds the
full Σa_i=Σz_i/y_i; the weighted sum gets the debited a'≤a), and the code
correctly subtracts the full haz (the quantity paired with j₀ in the base
code), but a reader cross-checking the two docs could conclude the −4a term
is under-charged. One clarifying sentence would fix it.

**O5. Robustness notes in the generated code.** (a) The guard
`B<=5100000000` is vacuous in mix110 (B is the constant 5071*U/1000=5.071);
it presumably matters for other verifiers the template is applied to.
(b) The C++ line `I mix=(336*trialJ+564*j0)/100-4*haz;` performs raw int64
multiplication with no checked() guard; it is safe only because upstream
require() calls bound the operands (md(j,j) and md(j0,j0) abort unless
j,j₀<3.2·10¹², keeping 336·trialJ+564·j₀ below ~1.8·10¹⁸ < 2⁶³; in practice
the values are ~10⁶–10⁹). A checked() wrapper would make this robust to
future edits.

## Dependencies accepted as cited (not re-derived here)

DUAL_GAP's triangle bound with the 1.55 sharpening at the row's λ (reviewed
in DUAL_GAP_REVIEW.md), including its preconditions b≤.78 (here via
rat≥.22) and h≤f≤.07≤.16; HARMONIC's equation (1) form and the full/weighted
floor roles behind the base code's (budget,j) and (haz,j₀) pairings; the
frozen recursion Bα≥K(1−1/(Sℓ)) and K≥4.037 (WINDOW, via OVERLAP.md);
OVERLAP's per-rank α floor behind alphaMin; the radial inequality shape
(rp+B·first+second)/(B−rp) and the second-level term bonus (pre-existing
base-verifier structure); the C=(S+K)y, D=Sy identities (SECOND_LAYER.md)
used to verify the rat and 1−J/S guards; n_v≤K+1 and B≥1+K behind α≤1 (O2);
the full mix110 band replay (not run, per instruction).

## Reproduction

- `python3 -B verify_joint_reciprocal.py` (from teamB_localization):
  `PASS 26 67/100 41/100 500 350`, `PASS 27 17/25 21/50 550 400`,
  `PASS 28 7/10 43/100 600 450` — the doc's 350+400+450 bins.
- Independent bin re-implementation: 0 failures over all 1200 bins.
- Fine-grid per-rank check (true feasible region): 0 violations, minimum
  margin 2.8·10⁻⁵ per row.
- Summation step: 19,932 random feasible instances, 0 violations; instances
  with u>d(α), α<λ do violate the per-rank inequality (constraint is
  load-bearing).
- Constants: 1/(.78+.07/6)²=1.595568>1.55; row asserts .174050≥.168100,
  .185020≥.176400, .194940≥.184900; A=3.36/3.32/3.28 and 4+4c=5.64/5.68/5.72
  match the code coefficients 336/564, 332/568, 328/572.
- Rounding simulation: trialJ≤exact and mix≤exact for all rows and
  frac∈{0,.01,.05,.07}.
- Round-trip: strengthen() reproduces /tmp/mix110.py and /tmp/mix110.cpp
  byte-identically after stripping the inserted lines; g++ -fsyntax-only and
  py_compile both pass.
- Not run (per instruction): the full mix110.cpp / mix110.py band replay.
