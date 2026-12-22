# Independent review of OVERLAP.md and verify_overlap.py

Reviewer: independent sub-agent. Prior theorems (WINDOW, COUPLED_PRICE,
SECOND_LAYER, INACTIVE_MASS, INACTIVE_TRANSFER, LIVE_BLOCK, HARMONIC,
GEOMETRIC_WEIGHT, FINITE_PRICE, FINITE_GAP, UPPER406) are taken as
hypotheses. No replays were run per tasking; replay-dependent claims
(margin, box counts, chord excess) are not independently confirmed.

## Verdict

No blocking error found in the overlap accounting (R' replacement), the
box_x mechanism, the S-cap in the local error term, the constant changes,
or the interval directions — all were independently re-derived and match
the document and code. Two objections are recorded: (1) the harmonic
triangle formula is applied without verifying its precondition λz≤Z in
code, and the full-triangle area overcounts when that condition fails;
(2) the shift allowances .044/.040 have exactly zero slack at δ=.016,
so SECOND_LAYER's "dominate" no longer holds strictly. Two minor
robustness notes complete the review.

## Independent derivations (checks with no objection)

### Overlap accounting: the R' replacement (OVERLAP.md §1)

**Claim A: P ≥ (R₀−R)(1+H).** From GEOMETRIC_WEIGHT and FINITE_PRICE,
P ≥ (C/Q)(1−Q)/(1+L)·(1+H). From FINITE_PRICE's (1−Q)/Q ≥ L/p one gets
1/Q ≥ (p+L)/p, hence Q ≤ p/(p+L) and 1−Q ≥ L/(p+L). Therefore

    (C/Q)(1−Q)/(1+L) ≥ (C/Q)·[L/(p+L)]/(1+L)
                      ≥ R_lo·L_lo/((p_hi+L_lo)(1+L_hi)) = R₀−R,

where the last equality is the code's `R0=md(cq,U+dd(dd(l,P+l),U+L))`
with cq a lower bound on C/Q, l=L_lo, P=p_hi, L=L_hi. All interval
directions are correct (verified numerically). Confirmed.

**Claim B: uncharged fraction ≥ J/(1+L+J).** In SECOND_LAYER's
pre-rescaling bound N ≥ Σ T_j/(D−Y_j), a depth-2 child x entered through
an inactive positive rank (Y_j=A) contributes T_j-part
w_x·n_x·L_x, and the bound divides by D−A, so the effective charge
against its weighted score w_x·n_x is L_x/(D−A). With
L_x ≤ b−μ = (1+L)y and D−A = (S−p)y = (1+pk')y = (1+J+L)y:

    L_x/(D−A) ≤ (1+L)/(1+L+J),  so uncharged ≥ 1−(1+L)/(1+L+J) = J/(1+L+J).

(Verified: 1−(1+L)/(1+L+J) = J/(1+L+J) identically.) Rescaling T_j by
dD/T ≤ 1 only reduces the charge, so the fraction survives rescaling.
Deeper prefix occurrences (depth ≥3) appear in neither F₀ (first level)
nor N₀ (second level), so their full score is additional. Since
J/(1+L+J) ≤ 1, the total additional score is ≥ (J/(1+L+J))·P.
Confirmed.

**Claim C: R' = R+(R₀−R)J/(1+L+J) can replace R in the radial bound.**
The radial identity (K+1−C/Q)H = C/Q + Σ_nonroot w·n_v with
Σ_nonroot w·n_v ≥ F₀+N₀+α(1+H), α = J(R₀−R)/(1+L+J), gives

    (K+1−C/Q−α)H ≥ C/Q+α+F₀+N₀.

Relaxing K+1−C/Q−α ≤ B−R−α = B−R' (since B≥K+1, R≤C/Q, H≥0) and
C/Q+α ≥ R+α = R' yields (B−R')H ≥ R'+F₀+N₀. Valid when B>R', which
holds because R' ≤ R₀ < B on surviving boxes (R' ≤ R₀ since
J/(1+L+J) < 1; verified numerically). Confirmed.

**Code mapping.** `jlive=max(0,md(p,k)-L)` is a lower bound on
J = pk'−L (p_lo·k_lo − L_hi). `dd(jlive,U+L+jlive)` = J_lo/(1+L_hi+J_lo)
rounded down; ∂/∂J[(J)/(1+L+J)] > 0 and ∂/∂L < 0, so lower J and upper L
give a lower bound — matching "Use lower J and upper L."
`rp=cq+md(R0-cq,…)` is a rounded-down lower bound on R'.
`mass=max(mass,dd(rp+F₀+bonus,B-rp))` uses rp in both numerator and
denominator; numerator is a lower bound on R'+F₀+N₀ and denominator
B−rp ≥ B−R' (since rp ≤ R'), so the rounded-down quotient is a valid
lower bound on H. All directions correct. Confirmed.

### Harmonic triangle formula (OVERLAP.md §2)

The improvement to the reciprocal of L_i+Y_i is
[m−(1/λ−1)u_i]₊/D². Summing with weights w_i over [0,Z] gives the
integral ∫₀^Z [m−(1/λ−1)u]₊/D² du. When the triangle fits
(mλ/(1−λ) ≤ Z), this evaluates exactly to λ/(2(1−λ))·(m/D)²
(verified numerically to machine precision). The code implements

    lam = md(dd(4037000000,B), dd(l,U+l))        — λ = (4.037/B_hi)·(L_lo/(1+L_lo))
    unused = max(0, md(p,k)−L−du(S+B−U,B))        — lower bound on [J−(S+K)/B]₊
    frac = dd(unused,S)                           — lower bound on m/D (lower num, upper den)
    j += md(dd(lam,U−lam), md(frac,frac))//2      — λ/(1−λ)·frac²/2, all rounded down

Interval directions: 4.037/B_hi ≤ 4.037/B_true (B upper);
L_lo/(1+L_lo) ≤ L_true/(1+L_true) (x/(1+x) increasing); x/(1−x)
increasing in x so λ_code/(1−λ_code) ≤ λ_true/(1−λ_true); frac is a
lower bound on m/D; all products and the final //2 round down. λ < 1
guaranteed since 4.037/B ≤ 4.037/5.054 ≈ 0.799 and L/(1+L) < 1, so
U−lam > 0. All correct. The insertion point is after the AM-GM
correction `j+=md(j,j)//482` and before `if budget<=j:`, matching
"on top of the finite AM-GM correction." Confirmed.

**Equivalence:** λz ≤ Z ⟺ mλ/(1−λ) ≤ Z (since m = z−Z; verified
numerically on multiple parameter sets). This is the precondition for
the full-triangle formula — see Objection 1.

### box_x replacing .134 (OVERLAP.md §3)

The patch replaces `dd(md(jlo,jlo),656*P)` (which appears exactly twice
in verify_tangent_price.py: once in the Python path, once in the C++
path of the `gap` computation) with

    md(U+dd(U,P), dd(md(jlo,jlo)+241*md(max(box_x,134000000+0*box_x),
                                          max(box_x,134000000+0*box_x)),482*P))

= (1+1/P)·(J² + 241·max(x₀,.134)²)/(2·241·P).

Compared to verify_second.py's
`md(U+dd(U,P),dd(md(jlo,jlo)+258*md(134000000,134000000),516*P))`,
the changes are exactly: n 258→241, divisor 516→482 (=2n), and the
constant .134² → max(x₀,.134)². This matches OVERLAP.md's "use
max(.134,x₀) for bands from 24 to 30."

Mechanics verified:
- The reset `box_mass=low_mass; box_x=box_w=0;` is prepended before the
  `if(L<=U)` block in tangent_cut, so box_x defaults to 0 when the
  tangent test is skipped — matching "box_x defaults to zero outside
  the tangent test." With box_x=0, max(0,.134)=.134 reproduces the
  verify_second.py behavior. Safe default. Confirmed.
- `box_x=x` captures the final iterate of the 4-step fixed-point loop;
  early `return true` inside the loop rejects the box before box_x is
  read, so no stale value is used. Confirmed.
- The `+0*box_x` type hack ensures the literal 134000000 has type I
  (int64_t) in C++ so `max` deduces the correct template argument;
  in Python it is a no-op. Both paths compute the same value. Confirmed.
- Only the `gap` (Δ lower bound) occurrences are patched; the
  `dd(md(J,J),656*P)` in the `rhs` computation (capital J, different
  string) is untouched — matching "leaving the isolated tail term
  unchanged." Confirmed.
- The reset runs at the top of each integral invocation before any
  recursive child visit, preventing cross-box leakage. Confirmed.

### S-cap in the local error term

verify_overlap.py changes `du(band[1]*U,…)` to
`du(min(band[1]*U,U+mu(P,U+K)),…)` (and the C++ analog). Since
S = 1+p(1+k') exactly (COUPLED_PRICE), S ≤ 1+p_hi(1+k'_hi) =
`U+mu(P,U+K)`, and S ≤ S_band_hi within the band. The error term is
increasing in S, so the smaller upper bound gives a valid tighter
bound. Matches "use S≤min(S_band_hi,1+p_hi(1+k'_hi))." Confirmed.

### Constants

| Constant | OVERLAP.md | verify_overlap.py | Match |
|---|---|---|---|
| κ | 4.054 | `'4050'→'4054'`, `'5050'→'5054'` (B=5.054=1+κ) | ✓ |
| n | 241 | `'48*328'→'48*241'`, `'656*P'→'482*P'`, AM-GM divisor 482=2·241 | ✓ |
| m_chord | 226 | `'300,g0'→'226,g0'` | ✓ |
| δ | ≤.016 | `'120,10000'→'160,10000'`, `'12000000'→'16000000'` | ✓ |
| errors | .051/.058/.043/.034/.026 | base .03/.03/.01/0/0 + increments {24:21,29:28,30:33,32:34,36:26} | ✓ |
| sub-24 errors | unchanged from SECOND_LAYER | identical patch pairs to verify_second.py | ✓ |
| shift allowances | unchanged (.044/.040) | `'330,10000'→'440,10000'`, `'300,10000'→'400,10000'` | ✓ |

Error totals verified numerically: .03+.021=.051, .03+.028=.058,
.01+.033=.043, 0+.034=.034, 0+.026=.026. Confirmed.

The patch() `repeats` dict is identical to verify_second.py's and the
counted patterns live in the same target files (verify_tangent_price.py,
verify_cap4050.py), so the expected counts carry over. The `common`
source pattern `'24:12,29:18,30:22,32:23,36:14'` appears once (Python
dict literal) and the C++ ternary chain is patched separately — counts
are correct. Confirmed.

Module mutation order (cap4050 exec → tangent_cut 5050→5054 → finite() →
box reset → verify_tangent_price exec) matches verify_second.py's
validated order. Confirmed.

## Objections

1. **Harmonic triangle applied without verifying λz≤Z**
   ([OVERLAP.md §2, "Its triangle ends by Z since λz≤Z"]; 
   [verify_overlap.py finite(), the `lam`/`unused`/`frac`/`j+=` block](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_overlap.py)).
   The formula λ/(2(1−λ))·(m/D)² is the area of the *full* triangle
   ∫₀^{mλ/(1−λ)} [m−(1/λ−1)u]/D² du. It equals the true improvement
   only when the triangle fits inside [0,Z], i.e. mλ/(1−λ) ≤ Z, which
   is equivalent to λz ≤ Z (since m=z−Z; verified numerically). When
   λz > Z the triangle is truncated at Z and the true improvement is
   [mZ−(1/λ−1)Z²/2]/D², which is *strictly less* than the full-triangle
   formula (verified numerically: e.g. m=0.3, λ=0.5, Z=0.15 gives
   truncated 0.03375 < full 0.045). Because the code's `frac` and
   `lam` are lower bounds that can be arbitrarily tight, the code
   formula can exceed the true truncated improvement, overcounting and
   invalidating the rejection. OVERLAP.md asserts "since λz≤Z" as a
   mathematical fact, but verify_overlap.py never checks it — there is
   no assertion or guard relating `lam`, `jlive`, and
   `du(S+B-U,B)`/`S`. Either (a) add an explicit check
   (e.g. reject/skip the bonus when lam·J_lo > (S+K)_hi/B), or
   (b) document where λz≤Z is proved from the window constraints.
   This is the one finding that could be blocking if λz>Z occurs on
   any surviving box.

2. **Shift allowances have zero slack at δ=.016**
   ([OVERLAP.md §3, "shift allowances of SECOND_LAYER remain valid"]).
   SECOND_LAYER.md states the allowances .044 and .040 "dominate"
   11δ/4 and 10δ/4 — true at δ=.015 (slack .00275 and .0025). At
   δ=.016, 11·.016/4 = .044 and 10·.016/4 = .040 *exactly equal* the
   allowances (verified numerically; slack = 0). The inequalities
   ≥ still hold so the bound is valid, and OVERLAP.md's weaker word
   "remain valid" is accurate — but "dominate" (strict) no longer
   applies, and any future increase of δ silently breaks validity.
   No embedded rational check directly asserts 11δ/4 ≤ .044; the
   existing asserts ((24/16+1.11)·δ ≤ .0418 and (20/16+3)·δ ≤ .068)
   cover the sub-24 errors, not the shift allowances. Recommend adding
   an explicit `assert 11*delta/4 <= F(44,1000)`-style check.

## Notes (nonblocking)

- The `start` patch in `finite()`
  ([verify_overlap.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_overlap.py))
  does `c.replace(start, ...)` for `'if budget<=j:'` without the
  `assert c.count(start)==1` guard that the adjacent for-loop patch
  has. The count is 1 by construction (the for-loop replace preserves
  the pattern), but an explicit assert would match the file's own
  conventions. Same fragility class as SECOND_LAYER_REVIEW Objection 3.
- OVERLAP.md §2 says "Testing the raw score at b and dropping
  nonnegative terms gives n_i≥K L/(1+L). Thus w_i≥λz_i for
  λ=(4.037/B)L/(1+L)." The step from n_i≥K·L/(1+L) to
  λ=(4.037/B)·L/(1+L) requires K ≥ 4.037 (so that K/B ≥ 4.037/B);
  the doc does not state where the lower bound K ≥ 4.037 comes from.
  The code hardcodes 4037000000, consistent with the g₀/(1−g₀) > 4.037
  assertion, but the doc should cite the source of the 4.037 lower
  bound on the relevant score coefficient.
- `box_x` captures the *final* iterate of the 4-step fixed-point loop.
  OVERLAP.md justifies max(.134,x₀) by "the first affine piece extends
  to c₁/h=1+x" without specifying that the final iterate (rather than
  an intermediate one) is a validated lower bound on the affine
  extent. If the iteration is monotone from below this is fine; the
  doc should say so explicitly.
- Replay-dependent claims not independently confirmed (per tasking):
  minimum margin 231426145 trillionths; chord excess 18803965
  trillionths at m=226; C++ box counts
  `5221 8603 270849 299353 72809 26325 13247 16271 19703`; PASS of
  both `python3 -B verify_overlap.py` and `--python`.
- The tight assert `g/(1−g)+δ < 4.054` with g=.801504, δ=.016 gives
  4.053926 < 4.054 (slack ≈ 7.4e-5). Valid but very tight; noted for
  awareness.

## Reviewed snapshots

- `OVERLAP.md`: `a54f458c5c543df6a2b725c40981f1bd5f541580ab5d6a731994b5101bd7d4b6`
- `verify_overlap.py`: `aef6cfa6c4ce056348fdab6c8cb9c9f3eb63e1c1da043373a48306f1d7e41683`
- `verify_second.py`: `1b4befa7e221372b25ffd782c8d25475454143c196c446fa4931cdfc0d4ada34`
- `SECOND_LAYER.md`: `6d334219b63f9635b39eaa070fde5379dc2363f7edeaecd6b8c9d967e97a803c`
- `tangent_cut.py`: `3a4dbed16485a2c761a76c95cb3265877d2fa0827665a9e604efff47735e9ffe`
- `verify_tangent_price.py`: `6a85b80f0f5e4a53d39941d6fc657ce48c8f78e187d24a58abf9f4e786f60806`
- `verify_cap4050.py`: `4bd1afc8f09db2f400d9e4e7743dd502965c74efe2a7d5976148713cb598242e`
- `HARMONIC.md`: `e19893c50e1ca5ab77e30af268f55471d2537082fb47aa49c126677bf562226b`
- `GEOMETRIC_WEIGHT.md`: `f261260d15b0384347414df90624594212bda4a83ec2ab8b090b0a03526a3b01`
- `FINITE_PRICE.md`: `93eb7256062be5006481f4d6dafaecfbfd5306a038384d94347c812fdbaade58`
- `FINITE_GAP.md`: `2c58c0fdc7e8be368518acbcc45030097ebdec492461b335aa565396667f4d13`
