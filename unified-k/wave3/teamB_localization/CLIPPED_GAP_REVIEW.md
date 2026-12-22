# Independent review of CLIPPED_GAP

## Verdict

I found no mathematical or fixed-point sign error in the new clipped-gap
bound. The initial-integral estimate, tail Jensen step, conditional
projected-mass bound, and final clipping argument are consistent with the
cited LIVE_GAP/PROJECTED_MASS framework. The current transformer also
reproduces both supplied 113-116 examples byte-for-byte.

Verification is still incomplete. The drivers changed during this review:
in the latest snapshot, `verify_113.py` applies
`kernel(credit(boost(...)))` with the correct `n=116` and `e=.032`, while
`verify_117.py` still applies only the older projected-mass boost. Thus the
117-120 driver does not yet test this bound. The supplied `/tmp` examples
and log predate the new 113 kernel composition, and the log is only partial;
neither is evidence of a complete current nine-band pass. The parameter
substitutions themselves match the 113-120 table in PROJECTED_MASS.md.

## Scope and checks performed

Reviewed:

- [CLIPPED_GAP.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/CLIPPED_GAP.md)
- [clipped_gap.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/clipped_gap.py)
- [verify_113.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_113.py)
- [verify_117.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_117.py)
- [/tmp/clip113.cpp](/tmp/clip113.cpp) and [/tmp/clip113.py](/tmp/clip113.py)

I also checked the relevant definitions in
[LIVE_GAP.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/LIVE_GAP.md),
[PROJECTED_MASS.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/PROJECTED_MASS.md),
[INITIAL_RATIO.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/INITIAL_RATIO.md),
[OVERLAP.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/OVERLAP.md),
[TANGENT_PRICE.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/TANGENT_PRICE.md), and
[PREFIX_MEAN.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/PREFIX_MEAN.md).
For the concurrent wiring update I also inspected
[kernel_price.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/kernel_price.py)
only for transformation interaction; I did not independently prove its
separate kernel inequality.

Cheap checks only:

- Static parameter and error-table audit of both drivers.
- Removal and regeneration of the inserted block in each `/tmp` example;
  the current [clipped_gap.py:2](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/clipped_gap.py:2)
  reproduced each original file exactly.
- Python parsing of both drivers, the transformer, and `/tmp/clip113.py`;
  `g++ -std=c++17 -fsyntax-only` passed for `/tmp/clip113.cpp`.
- 576 deterministic exact-Fraction cases checking that every computed
  fixed-point stage is no larger than its exact rational reference.
- 464 valid case-split/clipping combinations and five exact Jensen
  partitions, including zero padding and `m=114`.

I did not run either full verifier, execute the branch-and-bound examples,
change git state, or delegate.

## 1. Projected mass, logarithm, and signs

For `Delta<=e`, PROJECTED_MASS with `D=e` gives

    barX >= 1 + (p*k' + 4.037 - e)/(1+p).

The implementation at
[clipped_gap.py:12](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/clipped_gap.py:12)
uses upper `P`, lower `k`, and downward `md`/`dd`. This is conservative:
the fraction is decreasing in `p` on the stated domain because
`k'<=1.63<4.037-e`; the transformer restricts `e<=1`, so even at `e=1`
the constant is `3.037>1.63`. Lower `k'` and downward rounding only
decrease the result.

The next three stages are also in the correct direction:

- `ratioX=dd(floorX-U,floorX+U)` rounds down `(X-1)/(X+1)`, which is
  increasing in `X`.
- `logX` retains the four positive terms
  `2*(w+w^3/3+w^5/5+w^7/7)` and rounds every product down. Discarding
  the remaining positive atanh terms is safe for a lower bound.
- `tailX=max(0,logX-du(L,p))` subtracts an upper bound on `L/p`, using
  upper `L`, lower `p`, and upward `du`.

These are exactly the operations used by PROJECTED_MASS, as claimed at
[CLIPPED_GAP.md:27](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/CLIPPED_GAP.md:27).

## 2. Initial length and initial integral

The code uses `x=max(box_x,.133)` at
[clipped_gap.py:18](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/clipped_gap.py:18).
Both drivers explicitly make the same `.134 -> .133` substitution at
[verify_113.py:27](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_113.py:27)
and
[verify_117.py:27](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_117.py:27).
The constant is conservative relative to the earlier `.134` startup
floor. `box_x` is reset to zero outside the tangent block and is a
validated lower iterate, not a fixed-point identification; this agrees
with TANGENT_PRICE, OVERLAP, and PREFIX_MEAN.

On the inherited initial affine interval, `P0(1+s)=q-s`, the projected
profit is `p`, and `q<=p`. Hence

    g(1+s) = p-q+s >= s,
    p-g(1+s) = q-s <= p-s.

For `0<=s<=x` inside that interval and below `q`,

    g/(p-g) >= s/(p-s) >= s/p + s^2/p^2.

Integration gives

    I >= x^2/(2p) + x^3/(3p^2)
      = x^2/(2p) * (1+2x/(3p)).

The implementation at
[clipped_gap.py:19](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/clipped_gap.py:19)
uses upper `P` in both denominators and downward operations, so
`initialX` is a lower bound. The initial interval and tail interval are
disjoint in the LIVE_GAP decomposition, so adding the two credits does
not double count.

Documentation objection O1: CLIPPED_GAP.md cites SHORTER_FLOOR and
PREFIX_MEAN for the length, but the explicit `g(1+s)>=s` statement and
the initial-affine-interval domain are in INITIAL_RATIO/OVERLAP. Those
citations should be added. This is not a new numerical assumption: the
older gain in both supplied examples already uses the same
`max(box_x,.133)` initial length.

## 3. Tail Jensen step

On a noncontact piece of length `v_i` and constant projected profit
`P_i`, the LIVE_GAP pointwise estimate with `P_i` in place of the global
`p` gives

    T_i >= v_i^2/(2P_i^2) + v_i^3/(3P_i^3)
        = a_i^2/2 + a_i^3/3,     a_i=v_i/P_i.

There are at most `m=N-2` such pieces; zero padding handles fewer pieces.
The function `phi(a)=a^2/2+a^3/3` is convex and increasing for `a>=0`.
If `sum a_i>=t`, Jensen and monotonicity give

    sum phi(a_i) >= m*phi(t/m) = t^2/(2m)+t^3/(3m^2).

Multiplying by the true nonnegative `p` and then replacing it by lower
box `p` preserves the lower bound. Therefore

    p*T >= p*t^2/(2m) * (1+2t/(3m)).

The expression at
[clipped_gap.py:17](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/clipped_gap.py:17)
decodes exactly to this bound. Its `2*m` and `3*m` denominators are
correct; for the 113-116 example, `N=116`, `m=114`, and the generated
constants are `228` and `342` at
[/tmp/clip113.cpp:285](/tmp/clip113.cpp:285) and
[/tmp/clip113.py:231](/tmp/clip113.py:231).

## 4. Assembly and clipping

LIVE_GAP gives

    Delta >= barX * [r+(1+1/q)*(I+p*T)].

Since `q<=p` and `I+p*T>=0`, replacing `1+1/q` by `1+1/p` is a valid,
somewhat weaker bound. Under `Delta<=e`, replacing `barX` by lower `X`,
`I` by `initialX`, and `p*T` by `dropX` proves `Delta>=B`. The multiplier
at
[clipped_gap.py:20](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/clipped_gap.py:20)
uses upper `P` in `1+1/P`, lower `r`, and downward products, all in the
conservative direction.

The clipping argument at
[CLIPPED_GAP.md:22](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/CLIPPED_GAP.md:22)
is correct, including taking the maximum with the older unconditional
floor `G` before clipping. Let `H=max(G,B)`:

- If `Delta<=e`, both `G<=Delta` and `B<=Delta`, so
  `min(e,H)=H<=Delta=min(e,Delta)`.
- If `Delta>e`, no validity claim for `B` is needed:
  `min(e,H)<=e=min(e,Delta)`.

Thus `min(e,H)` is always a lower bound on `min(e,Delta)`. Without the
clip, the second case would be unsound when the conditional `B` exceeds
`Delta`; the exact case check found such counterexamples and confirmed
that clipping removes them.

In both examples the strengthened `gain`/`gap` is subsequently used only
in the local error clip at
[/tmp/clip113.cpp:292](/tmp/clip113.cpp:292) and
[/tmp/clip113.py:239](/tmp/clip113.py:239). The coefficient
`factor-price` is nonnegative because `factor=max(price,...)`, and the
error arithmetic rounds the added term up and the subtracted product
down. The new estimate does not enter the main integral's independent
`D` trial.

## 5. Driver parameter audit

All checked substitutions agree with the recomputed-mesh table in
[PROJECTED_MASS.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/PROJECTED_MASS.md):

| Quantity | verify_113.py (113-116) | verify_117.py (117-120) |
|---|---:|---:|
| cap `A` / `kappa` | 4.070 | 4.069 |
| `B=1+kappa` | 5.070 | 5.069 |
| odds allowance `e` | .032 | .031 |
| support bound `N` | 116 | 120 |
| `m=N-2` for clipped gap | 114 | 118 |
| chord steps | 112 | 116 |
| denominator after 4.037 factor | 4.069 | 4.068 |
| first / second shift | .088 / .080 | .08525 / .0775 |
| legacy linear bound | .096 | .093 |
| below 20 | .136 | .132 |
| below 24 | .0836 | .081 |
| reduced below 24 | .0821 | .0796 |
| minimum `r` for reduction | .0253 | .0245 |
| mass floor on [24,30] | 1.42 | 1.42 |
| initial length constant | .133 | .133 |

The 113 driver alone replaces `F(249,100)` by `F(2486,1000)` in the
scalar path at
[verify_113.py:120](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_113.py:120),
matching the documented `log(12)<2.486` scalar-only change.

Initial error additions through band ends `24,29,30,32,36,42` are:

- 113-116: `4313,5829,7023,7177,5052,1754`; adding the respective base
  `3000,3000,1000,0,0,0` gives totals
  `7313,8829,8023,7177,5052,1754`.
- 117-120: `4084,5573,6749,6893,4750,1409`; the same base accounting
  gives `7084,8573,7749,6893,4750,1409`.

The optional lists at boundary indices `233..239` are respectively
`7932,7836,7734,7627,7515,7399,7277` and
`7656,7559,7456,7348,7235,7117,6995`. Both `steps` dictionaries also
match the intended window values, and the 113 values appear consistently
in both supplied examples. The drivers contain mesh-membership assertions
for these thresholds, but I did not execute those assertions.

The supplied 113 examples consistently use `A=4070`, `B=5070`, local
denominator `4069`, `N=116`, allowance `32000000`, mass floor `142`, and
initial length `133000000`; see
[/tmp/clip113.cpp:15](/tmp/clip113.cpp:15),
[/tmp/clip113.cpp:279](/tmp/clip113.cpp:279), and
[/tmp/clip113.py:225](/tmp/clip113.py:225). Their byte-for-byte
regeneration check validates the clipped block, not the newer full driver
pipeline: both files still have the old `optimize/opt(beta,mu(c,h),...)`
call and predate the current `kernel_price` composition.

## 6. Current wiring and required follow-up

The drivers changed while this review was running. In the latest snapshot
actually read,
[verify_113.py:200](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_113.py:200)
contains `s=kernel(credit(boost(s,116),116,32000000))`. This applies the
clipped gap after the projected-mass boost and uses the correct 113-116
parameters. The subsequent kernel transform targets the separate
`optimize/opt(beta,mu(c,h),...)` anchor; it does not alter the clipped
variables or their error clip, so I found no composition conflict. Its
separate mathematics was outside this review.

In that same snapshot,
[verify_117.py:197](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_117.py:197)
still contains only `s=boost(s,120)`. The 117-120 clipped-gap wiring is
therefore still missing. Because the files were updated concurrently,
this wiring status should be rechecked if either driver changes again.

Before claiming both strengthenings are verified:

1. Retain the current 113 composition and add the equivalent 117-120
   application with `(n=120, allowance=31000000)` after its projected-mass
   boost. Regenerate the current 113 examples as well; the supplied `/tmp`
   files validate only the older clipped-block pipeline.
2. Add a cheap regeneration/regression check for both parameter sets,
   including `box_x=0`, `box_x>.133`, `t=0`, and cases on both sides of
   `Delta=e`.
3. Run the complete current verifiers in both languages. The existing
   [/tmp/clip113.log](/tmp/clip113.log) contains only `[1,20]` and
   `[20,24]` and predates the current kernel composition; it does not
   establish a nine-band pass for either the old or current full pipeline.

No source or driver was changed by this review; only this report was
written.
