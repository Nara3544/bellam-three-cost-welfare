# Lower activation: exact chord intervals and the remaining block seam

## Verdict

This note proves **new conditional odds intervals**, not a new full-activation
threshold.  The replayed inherited cubic chord witnesses give

- `k >= 100` with `K_k < A_lo + 0.037 = 4.074878172045273...`, inside the
  inherited `4.075` cap;
- `k >= 60` with `K_k < A_lo + 0.062 = 4.099878172045273...`, inside the
  outer `4.1` odds cap; and
- `k >= 50` with the larger bound `K_k < A_lo + 0.074 =
  4.111878172045273...`, which **does not fit `4.1`**.

Here `A = Gamma/(1-Gamma)`, `K_k = gamma_k/(1-gamma_k)`, and
`A_lo = 4.037878172045273... < A`.  The intervals are conditional on the
same chord-witness semantics, staircase feasibility, class nesting, and strict
monotonicity used by [activation-bridge/README.md][activation-readme].
They do not exclude inactive extremizers by themselves.

The blocked activation seam for the near-100 candidate remains the inherited
98--109 integral band `[30,32]`.  A targeted depth-72 replay and a separate
stronger-quadrature leaf diagnostic both remained unresolved.  Thus `100` is an
exact **odds**
starting point, not a proved activation starting point.  At `50`, even the
outer odds hypothesis of `JOINT_RECIPROCAL` fails for the replayed witness.

All new files are confined to this directory.  No inherited source or
certificate was edited, and no git operation or delegation was used.

## 1. Load-bearing estimates inherited from the activation bridge

The composition in [activation-bridge/README.md][activation-readme] uses the
following distinct inputs.  They must not be collapsed into one numerical
cap check.

| Input | Role in the composition | Status here |
|---|---|---|
| `FAMILY` bracket for `Gamma` | Supplies `A_lo < A < A_hi` | Rechecked exactly |
| Finite-class nesting | Gives `A <= K_k` | Inherited; not re-proved |
| Strict decrease of `gamma_k` | Propagates a chord bound upward in `k` | Inherited from `ADJACENT` |
| Passing `witness(m,K)` | Certifies `K_D^(m+1) < K`, then the true odds bound through staircase feasibility | Replayed for the rows below; semantics inherited |
| Direction `m+1 = k_lo` | Prevents using a certificate from above the window start | Checked for every new row |
| Cap fit `A_hi+delta < cap` | Supplies the actual box-test odds cap, including the scripts' upper-base assertion | Checked exactly |
| Nine startup integral bands | Excludes the inactive case in each `S` band | **Not proved by a chord**; see the targeted failures below |
| Attainment, adverse ties, and FULL_ORDER regimes | Allows the activated seller to enter the ordering reduction | Inherited; not re-proved |
| ORDER_ROWS/ORDER_SPLIT transfer | Excludes a remaining strict profit drop | Still a separate analytic/review seam; no staircase equality is claimed |

The small-odds startup notes have much stronger hypotheses than the new
intervals:

| Tool | Odds/proximity hypothesis | Consequence for this note |
|---|---|---|
| [EFFECTIVE_STARTUP.md][effective-startup] | `delta = K-A <= 10^-6`, with `K <= 501/124` | Not applicable at `delta = .037`, `.062`, or `.074` |
| [SHORT_STARTUP.md][short-startup] | `delta <= .00012` | Not applicable |
| [BANDED_STARTUP.md][banded-startup] | `delta <= .0006`, with the `501/124` cap | Not applicable |
| [JOINT_RECIPROCAL.md][joint-reciprocal] | `4.037 <= K <= B-1 <= 4.1`, plus box-level `alpha_i >= .15` and `Z >= .22` | Outer cap fits at `k >= 60`; fails for the `k >= 50` witness; other hypotheses are not replayed |

In particular, the uniform bounds in `EFFECTIVE_STARTUP` section 6 are
**post-activation** estimates.  They cannot be used to prove the activation
premise that they already assume.

## 2. One-chord interval construction

Let

```text
 g0  = 8015037351341863/10^16,       A_lo = g0/(1-g0)
 g1  = 801504/10^6,                  A_hi = g1/(1-g1).
```

The exact values are

```text
 A_lo = 8015037351341863/1984962648658137
      = 4.037878172045273...,
 A_hi = 25047/6203
      = 4.0378848944059325....
```

If the inherited exact witness passes at `(m, A_lo+delta)`, then, conditionally
on its cited semantics and monotonicity,

```text
 A_lo < A <= K_k < A_lo+delta       for every integer k >= m+1.
```

If additionally `A_hi+delta < cap`, then `K_k < cap` on that same interval.
The upper-base inequality is intentional: it reproduces the activation
scripts' own cap assertion rather than relying on a rounded decimal.

The following rows were replayed through the unmodified inherited
`verify_chord.py` and `verify_cubic_chord.py`.  Excess is the witness's printed
directed-rounding excess in trillionths, not an estimate of `K_k-A`.

| Label | `m` | `delta` | Replayed excess | Resulting odds interval | Cap check |
|---|---:|---:|---:|---|---|
| inherited 110 | 109 | `33/1000` | 60067189 | `k >= 110`, `K_k < 4.070878172045274...` | `4071/1000-(A_hi+delta) = 357/3101500 > 0` |
| near 100 | 99 | `37/1000` | 279821282 | `k >= 100`, `K_k < 4.074878172045274...` | `163/40-(A_hi+delta) = 357/3101500 > 0` |
| near 100, tighter | 99 | `181/5000` | 13667474 | `k >= 100`, `K_k < 4.074078172045273...` | `163/40-(A_hi+delta) = 14191/15507500 > 0` |
| near 60 | 59 | `62/1000` | 312761779 | `k >= 60`, `K_k < 4.099878172045273...` | `41/10-(A_hi+delta) = 357/3101500 > 0` |
| near 50 | 49 | `74/1000` | 71916861 | `k >= 50`, `K_k < 4.111878172045274...` | `A_lo+delta-41/10 = 11788863922101719/992481324329068500 > 0`; cap fails |

The exact cap margin at `4.1` is

```text
 4.1-A_hi = 3853/62030 = 0.06211510559406739... .
```

Thus `.062` fits and `.074` does not.  The thin positive margins are retained
as fractions; they are not rounded away.

These are certificates for the stated rows only.  Directed rounding makes
individual witness attempts non-monotone in `delta`, so a grid of failures is
not a proof of a minimal possible `delta`, and no optimality claim is made for
other profiles or witnesses.

## 3. Adding the uniform finite-hazard bound, block by block

[FINITE_MASS.md][finite-mass] and [DENSITY_PRICE.md][density-price] use a
different estimate from the chord.  For at most `N` live hazards, pad with
zero hazards.  If their survival product is `1/C`, AM--GM applied to the `N`
factors `1-a_i` (including the padded factors equal to one) gives
`(1/C)^(1/N) <= 1-(sum_i a_i)/N`.  If `t >= log C`, then
`C^(-1/N) >= exp(-t/N)`, and hence

```text
 sum_i a_i <= N(1-C^(-1/N)) <= N(1-exp(-t/N)).
```

Taylor's remainder for `exp(-u)` at degree three is
`exp(-xi)u^4/24 >= 0` for some `xi` in `(0,u)`, so
`1-exp(-u) <= u-u^2/2+u^3/6`.  With `u=t/N` this gives the rational upper
bound used by the drivers:

```text
 sum_i a_i <= N(1-exp(-t/N))
           <= H_N(t) := t - t^2/(2N) + t^3/(6N^2).
```

The derivative

```text
 H_N'(t) = 1-t/N+t^2/(2N^2)
         = (1+(1-t/N)^2)/2 > 0
```

justifies using an upper `t`.  For fixed `t` and `N > 2t/3`, increasing `N`
weakens the upper bound.  Consequently a block must carry its own upper count
`N`; a certificate at one `N` cannot be transferred to another `N` merely
because the chord cap is unchanged.  `FINITE_MASS` also has other `N`-dependent
mass and Cauchy estimates, so the whole driver must be replayed.

Using the inherited drivers' conservative convention `N =` upper endpoint of
the cost window, the formal block interface is

```text
 Block(a,b,cap):  a <= k <= b,
                  one passing chord at m=a-1 supplies K_k < cap,
                  and the finite-hazard instantiation uses N=b.
```

The arithmetic gives these candidates:

| Candidate block | Chord/odds leg | Finite-`N` leg | What is still missing |
|---|---|---|---|
| `[100,109]`, `N=109`, cap `4.075` | Verified by the `m=99` rows above | Same padding count as `verify_98.py` | The complete nine-band integral; `[30,32]` remains unresolved |
| `[60,69]`, `N=69`, cap `4.1` | Verified by the `m=59` row | A valid padding choice, but no inherited complete driver at these parameters | All block integral and box-level hypotheses; the upper comparison at `4.10` is explicitly unresolved in `UPPER408.md` |
| `[50,59]`, `N=59` | The replayed `m=49` row gives cap `4.111884894...` using `A_hi` | Padding arithmetic alone cannot repair the odds cap | The outer `4.1` hypothesis fails before an integral can be invoked |

These are **candidate block intervals**, not assertions that the corresponding
activation blocks have passed.  Only the chord/odds legs and the stated padding
algebra are verified here.

## 4. The separate post-activation `sqrt(29 delta)` bounds

[EFFECTIVE_STARTUP.md][effective-startup] section 6 states, after full
activation at its small-odds threshold,

```text
 max_i a_i <= sqrt(29 delta),
 1-P_0(z-)/P(z) <= sqrt(29 delta).
```

It also explicitly says that these absolute individual bounds do not bound the
total decline in the suffix maximum and that the ordered-strip hypothesis of
`UNIFORM` does not yet follow.  The exact arithmetic is:

| `delta` | `29 delta` | `sqrt(29 delta) < 1`? | `sqrt(29 delta) <= 1/200`? |
|---|---:|:---:|:---:|
| `.033` | `957/1000` | yes | no |
| `.037` | `1073/1000` | no | no |
| `.074` | `1073/500` | no | no |
| `10^-6` | `29/1000000` | yes | no |
| `.00012` | `87/25000` | yes | no |
| `.0006` | `87/5000` | yes | no |

Even the pointwise comparison with `UNIFORM`'s `epsilon = 1/200` would require

```text
 29 delta <= (1/200)^2
   <=> delta <= 1/1160000 = 0.000000862068965517...,
```

which is slightly stronger than `delta <= 10^-6`.  More importantly, satisfying
that pointwise comparison would still not bound the accumulated decline.  These
bounds therefore supply no shortcut around either activation or ORDER_SPLIT.

## 5. Bounded targeted replays and exact obstructions

The fast replay is:

```sh
python3.11 -B verify_lower_activation.py
```

It returned `ALL EXACT CHECKS PASSED (no activation integral certificate
claimed)`.  It checks the FAMILY bracket, all five chord rows and excesses,
cap margins, finite-`N` algebra and zero-padding samples, and the `sqrt` scale
comparisons using `Fraction` arithmetic.

The inherited low-`k` status is already explicit in
[HIGH_TRIALS.md][high-trials] and [MIXED_TRIALS.md][mixed-trials]: 87--90 has
an open integral, 91--97 is preliminary pending separate integral
verification, and 98--109 reached depth 68 on `[30,32]`.  The following new
bounded diagnostics did not close that seam.

### Depth 72, full `[30,32]` band

```sh
python3.11 -B targeted_replay.py --mode depth --timeout 90
```

The driver restricts the generated source to `[30,32]`, changes only the
in-memory depth guard from 68 to 72 and the exploratory node guard to five
million, and leaves the inherited cap, `N=109`, chord, and band parameters
unchanged.  It returned exit 1 with:

```text
[30,32] FAIL  boxes 1535836  cells 38418065  depth 72
unresolved at p=20961800435 k=431128679 r=0 L=388398758 (scaled by 1e9)
```

### Stronger leaf quadrature, diagnostic region only

```sh
python3.11 -B targeted_replay.py --mode quadrature --timeout 60
```

This run restricts attention to the recorded leaf region and changes the two
leaf quadrature counts from 2048 to 8192 in memory.  It returned exit 1 with:

```text
[30,32] FAIL  boxes 138  cells 10550  depth 72
unresolved at p=20961800435 k=431128679 r=0 L=388398758 (scaled by 1e9)
```

Both are inconclusive diagnostics, not counterexamples and not passing
certificates.  Temporary builds are created only beneath this directory and
removed after each run.  [targeted_replay.py][targeted-replay] preserves the
exact generation and patching procedure.

Separately, [UPPER408.md][upper408] records that applying its upper-comparison
construction at `4.10` hit the subdivision limit.  Thus the `k >= 60` outer
odds cap does not supply the missing upper-tail certificate either.

## 6. Exact verified/lacking seam ledger

**Verified conditionally on the cited inherited theorems:**

1. The exact FAMILY/odds bracket and all displayed chord replays and excesses.
2. The odds intervals `k >= 100`, `k >= 60`, and `k >= 50` with their stated
   respective caps; the first two fit `4.075` and `4.1`, respectively, and the
   last does not fit `4.1`.
3. The finite-`N` AM--GM/Taylor formula, its zero-padding convention, and the
   exact `sqrt(29 delta)` comparisons.
4. The reported targeted FAIL outputs and their unresolved coordinates.

**Still lacking:**

1. A complete inactive-extremizer exclusion for `[100,109]`; in particular the
   `[30,32]` integral leaf remains unresolved after both bounded diagnostics.
2. Any complete activation block at `[60,69]` or `[50,59]`, including all
   projected, mass, `alpha`, `Z`, upper-tail, and integral hypotheses.
3. Applicability of the `10^-6`, `.00012`, or `.0006` startup theorems at the
   much larger chord margins found here.
4. Any use of post-activation hazard bounds before activation, or any
   ordered-strip/total-decline conclusion from those bounds.
5. The independent analytic ORDER_ROWS/ORDER_SPLIT transfer and strict-drop
   exclusion.  Accordingly this note makes no claim that
   `gamma_k = tau_D^(k)` at any newly covered `k`.

## Reproduction and files

- [verify_lower_activation.py][verifier] — fast exact rational replay; no
  integral cover and no writes.
- [targeted_replay.py][targeted-replay] — bounded diagnostic generator; expected
  exit 1 for the two recorded unresolved runs.
- [README.md][readme] — this note.

[activation-readme]: /Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/general-lab/activation-bridge/README.md
[effective-startup]: /Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/EFFECTIVE_STARTUP.md
[short-startup]: /Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/SHORT_STARTUP.md
[banded-startup]: /Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/BANDED_STARTUP.md
[joint-reciprocal]: /Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/JOINT_RECIPROCAL.md
[finite-mass]: /Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/FINITE_MASS.md
[density-price]: /Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/DENSITY_PRICE.md
[high-trials]: /Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/HIGH_TRIALS.md
[mixed-trials]: /Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/MIXED_TRIALS.md
[upper408]: /Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/UPPER408.md
[verifier]: /Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/general-lab/lower-activation/verify_lower_activation.py
[targeted-replay]: /Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/general-lab/lower-activation/targeted_replay.py
[readme]: /Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/general-lab/lower-activation/README.md
