# BYPASS_PRICE_REVIEW.md — independent review

## Scope and verdict

Reviewed the current versions of [BYPASS_PRICE.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/BYPASS_PRICE.md) and [verify_bypass_price.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_bypass_price.py).

- `BYPASS_PRICE.md` SHA-256: `b1a768135ddfc0bcd7dc48f0c63401424db627638fdae12aee53fa2d77599a67`
- `verify_bypass_price.py` SHA-256: `6ef2ca6320a29968c1f5dd9c4dfa6aa39bdc23c643e49a9683a1d1b070cc4e83`

**Verdict: no precise mathematical gap found in the requested derivative, algebra, or interval-bound checks.** This is conditional on the hypotheses imported from [INACTIVE_BYPASS.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/INACTIVE_BYPASS.md), [INACTIVE_MASS.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/INACTIVE_MASS.md), [LIVE_BLOCK.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/LIVE_BLOCK.md), [RECORD_PRICE.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/RECORD_PRICE.md), [BLOCK_TRANSFER.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/BLOCK_TRANSFER.md), and [UNIFORM_REENTRY.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/UNIFORM_REENTRY.md). I did not reprove those prerequisites or the external attainment/frozen-certificate theorems.

## Derivative: tied, bypass, and equality cases

For the one-sided variation `c_eps=c-eps Q_1 x` with the original `qx` as unit, direct differentiation at fixed arguments `v>=c` gives

```text
 delta' = -u,     denominator' = u,     first-edge-gain' = u.
```

The case split in the note is correct:

1. **Winning rank `j=1`, including an initial tie.** The normalized cumulative winning profit `P` has `P'=1`; the first bid becomes the strict maximizer immediately after the decrease. Since `Z=v/x-P`, `Z'=-1`, so the physical common cutoff has velocity `-x`. This is exactly the tied case that a two-sided fixed-maximizer argument would miss.
2. **Bypass case `j>1`.** The first profit is strictly below `P` by the definition of the smallest winning rank. Thus, for sufficiently small `eps`, `P` and the common cutoff remain fixed. Finiteness of the parent set makes the required neighborhood uniform. Fixed selected reserves at or above the old `c` retain the same feasible bids and acceptances.
3. **A node at `v=c`.** The newly available first edge has limiting values `ell=g=0` and `Z=R`. Its gain is `O(eps)` and its leaf displacement is `O(eps)`, so leaf motion has zero first-order contribution; the gain derivative contributes the included `w n_1` term. Keeping other discarded edges absent, including at the root, gives a valid frozen lower certificate.

Unfolding this one-sided frozen variation and removing the below-`c` leaves by radial stationarity gives the displayed inequality

```text
 T + sum_{J'} w n_1 <= sum_J w (g + ell 1_{j=1}) delta/Z^2.
```

No derivative of a changing maximizer or of the envelope is used.

## Algebra and bounds

The subsequent estimates also check out:

- The high contact at value one and the smaller slope of rank `l` imply `j<=l`; if rank `l` is infeasible at the parent, every higher rank is infeasible as well.
- Cost ordering gives `g<=((F_l-q)/F_1)ell`. Also `Q_1 ell+g>=P`, because the zero mass at cost `c` and ranks through `j` have costs no greater than `c_j`; hence `g+Z>=R`.
- At a common-cutoff leaf, `n_1=K-delta/Z>=K-(g+Z)delta/Z^2`, and `n_1>=0`. Since `0<=ell<=1`, this implies `n_1>=ell[K-(g+Z)delta/Z^2]` by considering the sign of the bracket. Summing and applying INACTIVE_BYPASS (2) gives `sum_{J'} w n_1>=R T/Q_1`.
- For `j=1`, `g=u ell` and `g+Z=R`, so the extra motion term is bounded by `f>=1+u`. For `j>1`, `g<=Q_1(1/Q-1)ell<=f ell` and `g+Z>=R`. These are exactly the two cases in the definition of `f`, yielding `(Q_1+R+f)R T/Q_1<=f K e`.

Writing `E=z-Q c Hs`, edge cancellation at values at least `c` is equivalently

```text
 R Hs+e <= z Q_1/[Q(1-c)]
    <=>  Q(1-c)e <= Q_1 E,
```

so in particular `E>=0`. Together with `R T/Q_1=A/[Q(1-c)]`, this proves

```text
 [1/Q_1+1/((1-c)f)] A <= K E.
```

For the second test, INACTIVE_BYPASS (2), `Z<=R`, and `delta=K R b` give

```text
 K-delta/Z-delta g/Z^2 <= K(1-b),
```

because `R(Z+g)>=Z^2`. Using `e_J<=e`, `Q(1-c)e<=Q_1 E`, and `Q_1<=1` then yields `A<=K E(1-b)`.

## Reciprocal-bracket bounds

Let `B=1/Q_1+1/((1-c)f)`. The two lower bounds used by the checker are valid.

For `f=2-Q_1`, put `y=2-Q_1`, `a=1-c`, and `k=50/63`. Since `37/50<Q_1<=1`, `1<=y<1/k` and `1/Q_1>=y`. Therefore `B>=y+1/(a y)`, and the exact identity

```text
 y+1/(a y)-(2-k+k/a)
   = (y+1/y-2)+(1/a-1)(1/y-k) >= 0
```

proves `B>=2+k c/(1-c)`.

For `f=Q_1(1/Q-1)`,

```text
 B = (1/Q_1) [1+Q/((1-Q)(1-c))]
   >= 1+Q/((1-Q)(1-c)).
```

Thus `1+min(1+k c/(1-c),Q/((1-Q)(1-c)))` is a valid lower bound in either case. Both arguments are nondecreasing in `Q` and `c` (the first is independent of `Q`), so the coded lower endpoints point in the safe direction.

## Rational interval audit

The initial box covers the imported ranges `9/40<=t<=11/10`, `9/20<=Q<=1`, and, for this exclusion, `1/5<=c<=3/5`. The upper `c` endpoint is supplied by LIVE_BLOCK; the note correctly imports the other ranges through UNIFORM_REENTRY.

The endpoint directions in [verify_bypass_price.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_bypass_price.py) are outward:

- `C` is a degree-12 Taylor lower bound at lower `t`; `z=T(1-c)` is an upper bound from `z<=t(1-c_l)` and `c_l>=c`.
- `mu` and both lower bounds on `b` are safe. The first uses the monotonicity of `exp(t)-1-t`, upper `c` in the positive reciprocal term, and upper `Q` in the denominator. The second increases in `Q,c` and follows from inactivity.
- `D` is an upper bound: it uses lower `mu,C` and upper `z,T`, including the negative `C` terms. `H` is then a lower bound from INACTIVE_MASS (2). On boxes surviving the first rejection, `C/Q<200/69<L`, so its denominator is positive.
- `a=C/L` lower-bounds `z`. For `t<2`, `z/(1-mu+z/2-z/t)` increases in `z` on its positive domain. The coded denominator is an upper denominator at lower `z`; if it is nonpositive, the actual denominator is also nonpositive and the box is impossible. Otherwise the coded `Hs` is a lower bound.
- Local `e` upper-bounds `E` using upper `z` and lower `Q,c,Hs`; `A` lower-bounds `c C(1+H)` using lower `c,C,H`.
- The last two rejections use lower `A` and lower bracket, upper `E`, and upper `K=91/20`. The `A>K e(1-b)` test correctly uses lower `b`, hence upper `1-b`.

All divisions are guarded on surviving boxes, and the width guard raises `ValueError` rather than accepting an unresolved box.

## Execution and diagnostics

Running [verify_bypass_price.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_bypass_price.py) with `python3 -B` reproduced:

```text
PASS 22519
PASS price 629
```

A separate 20,000-sample diagnostic of both reciprocal-bracket bounds and the coefficient identity `(Q_1+R+f)/(f Q_1)=1/Q_1+1/((1-c)f)` passed, as did an exact rational check of the convexity identity above. These diagnostics supplement, but do not replace, the analytic checks.

## Precise gaps and residual coverage

**Blocking mathematical gaps: none found.**

One non-blocking verification-coverage limitation is precise: `verify_bypass_price.py` checks the final scalar necessary conditions only. It does **not** regression-test the new one-sided price derivative, including tied `j=1`, bypass `j>1`, or the `v=c` edge. Those cases are supported by the analytic review above, not by this script; a separate exact/finite-difference derivative regression would be needed to preserve that coverage after future edits.

No git commands were used, and no other file in the target folder was written.
