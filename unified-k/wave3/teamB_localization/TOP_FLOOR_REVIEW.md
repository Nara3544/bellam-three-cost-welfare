# Review of TOP_FLOOR.md / verify_top_floor.cpp

Reviewed: [TOP_FLOOR.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/TOP_FLOOR.md)
SHA-256: `65da7db05d48ea1706b7c9df929ff63d9b6d66906ec0a038d15962af8b5c9da5`
Reviewed: [verify_top_floor.cpp](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_top_floor.cpp)
SHA-256: `4b5da851c427810af6a8f307f5a4d5c47b27014c89d6dd268560fc39c8ebfcb8`

Checked against: [TOP_CONTACT.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/TOP_CONTACT.md) (conclusion taken as given per instructions), [FIRST_GLOBAL.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/FIRST_GLOBAL.md), [verify_first_global.cpp](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_first_global.cpp), [FIRST_GLOBAL_REVIEW.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/FIRST_GLOBAL_REVIEW.md), [HYBRID.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/HYBRID.md), [PREFIX_INTEGRAL.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/PREFIX_INTEGRAL.md), [INACTIVE_TRANSFER.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/INACTIVE_TRANSFER.md), [SPLIT_JOINT.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/SPLIT_JOINT.md), [SPLIT_LEAF.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/SPLIT_LEAF.md), [TAIL_MOTION.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/TAIL_MOTION.md), [PROJECTION_AND_VARIATION.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/prover/PROJECTION_AND_VARIATION.md).

Method: independent re-derivation of each claimed step; line-by-line code/doc correspondence; corner-wise interval-direction analysis of every new expression; compile and replay in /tmp (no git mutations, no repo writes except this file).

---

## Verdict

**Substantially correct.** Both replay claims reproduce exactly, the derivation of (2) from (1) re-derives cleanly with exact coefficient bookkeeping, every new interval expression in the checker is directed soundly (verified corner-by-corner including sign cases), and the first-global inheritance claims match the actual dependency structure of FIRST_GLOBAL.md. No blocking error found in the five requested areas. The objections below are one medium inheritance-depth concern and several low/presentational items.

## 1. Replay (verified, exact)

```
clang++ -O3 -std=c++17 -ffp-contract=off verify_top_floor.cpp -o /tmp/top_floor && /tmp/top_floor
→ PASS 11001893
```

Matches "Observed PASS 11001893 including internal boxes" exactly (`n` counts every `rec` entry, internal nodes included). The nextafter variant (lo/hi replaced by `nextafter(x,∓INFINITY)`) also prints `PASS 11001893` — the doc's "gives the same count" claim is exact. Both variants retain the logR ±1e-10 padding. Since the run printed PASS rather than "stop", no box hit the `w<1e-6` or `n>3·10⁷` limits, so every leaf was excluded by a test, never by exhaustion.

Instrumented run (counters added in /tmp, behavior unchanged, same PASS count):

| stage | exclusions |
|---|---|
| inherited FIRST_GLOBAL tests | 5,165,386 |
| chord test | 86,342 |
| new `u>P` discard | 9,074 |
| new final test (2) | 240,145 |
| new δ lower bound strictly fired | 476,423 (strengthening events) |
| `D·P≤r(1−P)` guard failures (→ subdivide) | 0 |

All new exclusion paths are load-bearing except the prefix-length guard, which never fired on this run (a sound guard; its inactivity means the checked region always satisfied `D·P≤r(1−P)` at P wherever the final test ran).

The retained protocol is the **post-review fixed** verify_first_global.cpp: `d` uses `A.h` and `al` uses `/H.l` with the `H.l>0` guard — the two direction bugs found in [FIRST_GLOBAL_REVIEW.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/FIRST_GLOBAL_REVIEW.md) are not present here. Initial box, split weights `{1,3,2,.22}`, cutoff 1e-6, and box limit are identical, as the doc states.

## 2. Frozen derivatives (eq. 1) — verified

- The parent-contribution formula matches PROJECTION_AND_VARIATION (5) exactly: per parent `w·[1_nonroot(K−n(v)) + n(t_i(v)) − (v−c_i)n'(t_i(v))/(1−a_i)]`, plus the `Σ_{w≠()}w_w = H` bracket ("J_i also contains H"). Root child slope `(1−c_i)/(1−a_i)·n'(t_i(1))` is the `v=1` case of the same form.
- The motion derivative is `dS/dx = Σ_{i≤b}(−f_iJ_i)(−P_i) = q·Σ_{i≤b}a_iJ_i` using (6) and `f_iP_i = qa_i`; two-sided feasibility at the attaining maximum gives (1). The listed ingredients check out algebraically: gain derivative `f_iP_i = qa_i`, cutoff velocity `dt_i/dx = −P_i/(1−a_i) = −P_{i−1}` at fixed parent.
- Strict domination of `c_b` over all suffix bids at every `v≤1`: `(v−c_b)F_b − (v−c_i)F_i = (1−v)(F_i−F_b) + q(x−Y_i) > 0`, so the ordered recursion on prefix children is valid at every parent; at `v<1` earlier prefix bids strictly dominate later ones (margin `(1−v)(F_j−F_i)>0`), and at `v=1` all prefix bids tie at `qx` — "ties at the high parent stay ties" is exact.
- Signed-extension convention at `v=c_i`: I verified the classification the doc asserts without proof. On the plateau, root children sit exactly at `c_{i−1}` (`v_{(i)}(x) = 1−P_{i−1}x = c_{i−1}(x)` identically in x), zero-weight edges sit at their own cost, and deeper prefix node values lie strictly between consecutive costs; suffix values are `≥U>c_b≥c_i` and prefix values `<c_b<suffix costs`, so no cross-region equality occurs. All occurring equalities are therefore structural ties that persist identically under the common-x motion, and the extended zero term has zero total derivative. Suffix quantities are frozen, so no suffix slope is taken. The convention is consistent.
- Suffix-edge feasibility under the motion: parents of suffix children are suffix nodes or the root (any node with value `>c_b` has incoming rank `>b`, since rank-`l≤b` children have values `<c_l≤c_b`); their values are fixed and `≥U`, and at reserves `≥U` all prefix prices (`<c_b<U`) are below reserve and irrelevant, so suffix comparisons are unchanged. Checks out.

## 3. Prefix slope bounds and the derivation of (2) — re-derived, verified

I re-derived (2) from (1) independently; the bookkeeping is exact:

- **RHS.** Per `i`, radial stationarity `H+Σ_nonroot w(K−n) = (1+H)/q` (INACTIVE_TRANSFER (2), same identity as FIRST_GLOBAL (2) since `T−H = (1+H)/q−H`) gives `H + Σ_{rank>i}w(K−n) = (1+H)/q − Σ_{rank≤i}w(K−n)`. Writing `n(t_i(v_p)) = K − (K−n(t_i(v_p)))`, the subtracted bracket per `i` is [excluded nonroots (rank `≤i`) deficits] + [rank-`i` children deficits with parent weights], whose total coefficient is exactly `W_{≤i} + (1 + Σ_{rank>i}w) = 1+H`. Each deficit has gain coordinate `≤p_i≤p` and is `≥ (δ−Kp²/2)/D` (HYBRID increasing-quotient bound, unconditional in sign). Included-parent weight `≤1+H` bounds the `K` term. Summing with weights `a_i` and dividing by `p` gives exactly the RHS of (2).
- **LHS root slopes.** The high-root bound `xP_{i−1}n'(t_i(1)) ≥ δ/(r+p_{i−1})²` makes the root term in `J_i` exactly `≥ δ/(r+p_{i−1})²` (since `(1−c_i)/(1−a_i) = xP_{i−1}`). Left rectangles for the decreasing `1/(r+z)²` over `[0,p]` give `Σ_{i≤b}a_i/(r+p_{i−1})² ≥ p/(rD) + u²/(r²R)`; the first-interval excess is exactly `u/r² − u/(rR) = u²/(r²R)`. Dividing by `p` yields the first two terms of (2) verbatim.
- **LHS nonroot slopes.** `(v−c_i)/(1−a_i) · 1/(xP_{i−1}) = (v−c_i)/(1−c_i)` (since `(1−a_i)xP_{i−1} = xP_i = 1−c_i`), confirming the doc's multiplier. The inequality `(v−c_i)₊/(1−c_i) ≥ (v/x−D)₊` verifies: `c_i/x = 1+r−P_i ≤ r+p` (because `1−P_i ≤ p_i ≤ p`) and `1−c_i = xP_i ≤ x`. All nonroots with `v>c_b` have incoming rank `>b`, hence are parents for every `i≤b`; excluded nonroots (`v≤c_b`) have `v/x−D ≤ c_b/x−D ≤ 0`, so with the flow identity `Σ_nonroot wv = xa` (consistent with FIRST_GLOBAL's `Σw(1−h) = a−rH` under `v=1−xh`), `Σ_{v>c_b}w(v/x−D)₊ ≥ (a−DH)₊`. With `r+p_i ≤ D` this gives the third term `δ(a−DH)₊/D²` after dividing by `p`.
- **Weakening p→P.** The doc's "the left decreases and the right increases" is correct but non-obvious: the right side increases because `f(p) = (δ−Kp²/2)/(r+p)` satisfies `f'(p) = −(Kpr + Kp²/2 + δ)/(r+p)² < 0` always, so `P≥p` gives `f(P)≤f(p)`. A naive sign case-analysis (numerator and denominator treated independently) suggests ambiguity when `δ<Kp²/2`; the monotonicity resolves it. Worth one sentence in the doc.
- **Header coherence.** `z_i = f_i(1−c_i)/q = a_iY_i`, so the last strict split's `t = Σ_{i<j*}a_iY_i ≥ Σ_{i≤b}a_ix = xp` (the last split `j*≥b+1` exists since `Y_b=x>max_{i>b}Y_i`), and `t<17/100` is SPLIT_JOINT. The plateau-vs-first-block distinction (`b` vs SPLIT_LEAF's smallest maximizer `r`) is correctly stated.

## 4. First-global inheritance with ties — structurally verified

- The retained code is byte-identical to verify_first_global.cpp through the chord test; only the final (4) test is replaced. In FIRST_GLOBAL.md, the only step needing a strict first record is the separate variation raising `c₁` alone, which feeds only the `J₁≥0` conclusion (4). Dropping that test removes exactly the strictness-dependent step, as the doc claims.
- Weak first dominance suffices for the retained steps: `(v−c₁)F₁ − (v−c_i)F_i = (1−v)(F_i−F₁) + q(Y₁−Y_i) ≥ 0` under `Y₁=x≥Y_i` (ties included), so suffix edges select values `≥c₁`, first leaves sit at the rank-one cutoff (first price wins ties), and a parent at `c₁` has `ℓ=0` — each doc claim matches the mechanism in FIRST_GLOBAL.md.
- The fixed-R (first-hazard) variation with ties is covered by SPLIT_LEAF's two-sided motion ("All positive bid comparisons at c are preserved, including ties… feasible on both sides"), which is exactly the doc's citation. The gain bound uses only `Y_i≤x`; `KG=C+δH` and the flow identities are algebraic at any frozen maximizing tree; `δ≥A²/2` follows from `d ≥ 1/q−1−A ≥ A²/2` and `δ=d/x≥d`, tie-independent; box coverage (`A∈[1/8,9/5]`, `r<4`, `H≤2κ/A<128`, `u∈(0,1)`) inherits since each bound is algebraic or uses only `Y_i≤x`. The `t≤1/q` bound (`exp(A−u)/(1−u)` increasing in both arguments, box minimum at `(A.l,u.l)`) was already validated in the FIRST_GLOBAL review and is unchanged here.

## 5. Numerical directions (new code) — verified sound corner-by-corner

- **New δ lower bound** `d=max(d.l, (sq(r)*(kl/R − th*(1+H)/(1−u)/(1+e))).l)`: from FIRST_GLOBAL (3), `δ·Σ_suffix wℓ/z² = K(1+e)/R − T/(1−u) =: N > 0` at realizable points, and `Σ_suffix wℓ/z² ≤ (1+e)/r²` (root `1/r²`; nonroots `≤ e/r²` since `z=R−uℓ≥r`), giving `δ ≥ r²[K/R − T/((1−u)(1+e))]`. Directions match the doc (lower K=`kl`, upper 1/q=`th`, lower `e`); corner analysis confirms the interval `.l` under-estimates the bound in all sign cases (when the bracket's lower end is negative the `max` keeps the old `d.l`, still sound). Placement after the chord test and before the guard is fine; it uses `e` after its final update.
- **`u>P` discard** (`u.l>P.h → exclude`): sound, since realizable points under the assumption have `u≤p≤P`.
- **Prefix-length guard** (`(D*P−r*(1−P)).h>0 → return false`): conservative in the right direction — passing at `P` implies `D_true·p ≤ r_true(1−p)`; failing subdivides, never excludes, matching "subdivided, never counted as passing".
- **Final test**: LHS terms lower-bound `δ/(rD') + δu²/(r²RP) + δ(a−D'H)₊/D'²` (lower `d`,`al`; upper `r`,`D`,`R`,`P`,`H` in denominators/`DH`; `P≥p` in the denominators is the conservative direction) and the RHS expression upper-bounds `(1+H)[1/q+K−(δ−KP²/2)/D']` — the crux term `X=(d−k·sq(P)/2)/D` satisfies `X.l ≤ (δ−KP²/2)/D_true` in all sign cases (for negative numerators the interval division takes the smallest denominator, which is exactly the safe corner). Hence `.l>0` implies `LHS_true > RHS_true`, contradicting (2). Sound.

## 6. Objections

1. **(Medium) Prefix-only inheritance of the HYBRID (Early) deficit bound and the PREFIX_INTEGRAL slope bound is asserted in one sentence.** The cited proofs are written for fully diagonal sellers; TOP_FLOOR's seller has a non-diagonal suffix and an actual mean that includes suffix costs. Mitigating structure I verified: the plateau prefix is itself exactly diagonal (`Y_i=x` for `i≤b`); children of nodes at values `≤c_b` have prefix ranks only (suffix costs exceed the parent value); and every slope-bound evaluation point `t_i(v_p)` for `v_p∈[c_i,1]` lies in `[U_i,c_i]⊆[s,c_b]`. But the doc does not show why the estimates survive the larger actual mean, nor re-state the induction for a truncated prefix. TOP_CONTACT §2 set the precedent of spelling this out for UNIFORM/ENDPOINT ("truncating the mean… the induction applies even at the last endpoint"); the same treatment is needed here, since both the RHS deficit term and all three LHS slope terms of (2) rest on it.
2. **(Low) Tied-case feasibility of the radial (r-) variation is argued only by analogy.** SPLIT_LEAF covers the fixed-R motion with ties explicitly; the r-variation (all `Y_i` scale with `y` fixed, ties preserved) inherits FIRST_GLOBAL's feasibility argument, which was written for strict `Y₁`. One sentence noting that the conjugation argument preserves ties would close this.
3. **(Low) The `v=c_i` persistence claim needs its classification on record.** Objection 3 of §2 above: the doc asserts "persists there" without stating that the only occurring equalities are the structural ties (root children at `c_{i−1}`, zero-weight edges) with deeper prefix values strictly between costs. The claim is true, but a reader cannot verify it from the text.
4. **(Low/presentational) Slope-bound range phrasing.** "`xP_{i−1}n'(t_i(v)) ≥ δ/(r+p_i)²` for `v≥c_i`" has no upper limit on `v` while the estimates "apply through `c_b`"; the bound is really about `n'` on `[s,c_b]` (evaluation points `t_i(v)∈[U_i,c_i]`). Clarify to avoid the reading that the estimate is needed at parent values above `c_b` where suffix ranks enter the recursion.
5. **(Info) Not re-derived in this review** (reservations, consistent with prior reviews' practice): the adjoint/envelope computation behind `J_i`=(5) on a frozen tree whose suffix may contain bypasses (the doc's listed ingredients — gain derivative `qa_i`, cutoff velocity `−P_{i−1}`, mean derivative contributing `H`, parent motion inside the incoming cutoff slope — all check algebraically, and frozen suffix quantities have zero velocity, but the full unfolding was not re-run); the internal proofs of HYBRID/PREFIX_INTEGRAL/LAST-SPLIT; INACTIVE_TRANSFER (2)'s radial motion "with active first edges"; and a numerical finite-difference check of eq. (1) on randomly constructed tied-plateau sellers (the FIRST_GLOBAL review built such infrastructure for the strict case; none was built here). TOP_CONTACT's conclusion was taken as given per instructions.

## 7. Summary

Replay exact (both variants, `PASS 11001893`); eq. (1) setup, tie handling, and signed-extension convention verified; eq. (2) re-derived from (1) with exact coefficients (`1+H` subtracted coefficient, `u²/(r²R)` rectangle excess, `(v−c_i)₊/(1−c_i) ≥ (v/x−D)₊`, flow `Σwv=xa`); the p→P weakening verified via `f'(p)<0`; first-global inheritance matches the actual strictness dependency (only the dropped `c₁`-raising variation needed a strict record); all new interval directions sound; new tests confirmed load-bearing by instrumentation. The one substantive request to the author is objection 1: write out the prefix-truncation induction for the HYBRID/PREFIX_INTEGRAL estimates with the actual mean, as TOP_CONTACT did for UNIFORM/ENDPOINT.
