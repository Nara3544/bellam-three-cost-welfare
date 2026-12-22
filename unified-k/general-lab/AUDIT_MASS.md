# Adversarial audit of MASS.md and verify_mass.py

## Verdict and scope

I found **no algebraic, odds-conversion, or interval-cover counterexample** to the conditional claims

- one inactive positive rank: \(\eta=1-Q>1/56\);
- two inactive positive ranks: \(\eta=1-Q>1/26\).

The ordinary, non-optimized exact replay passes, and independent recomputation gives slightly stronger continuous bounds, approximately \(\eta>1/55.4283\) and \(\eta>1/25.2342\), respectively. The next integer strengthenings, \(1/55\) and \(1/25\), do **not** follow from the published interval maxima.

There is one replay-safety defect: `python3 -O -B verify_mass.py` also prints both `PASS` lines, because every test is an assertion and the file has no `__debug__` guard. This does not affect the documented non-optimized run, but an optimized run is not a certificate.

Two true premises should be made explicit in [MASS.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/general-lab/MASS.md): `W>0` for the strict `dW` step, and `C0<T+1` for the `a<2` domain reduction. Both follow from cited upstream material, as detailed below.

This audit checked the use and arithmetic of the upstream theorems. I replayed the exact rational witness and fixed-live arithmetic scripts, but did not rerun the very large eight- and seven-cost localization proofs; their published **unrestricted** theorem statements remain dependencies, not results independently reproved here.

## Replays performed

From [general-lab](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/general-lab), the principal command is:

```sh
python3 -B verify_mass.py
```

It printed:

```text
PASS 7 56 14194799787113035223757712171549757887/18725199879554565995931625366210937500
PASS 6 26 2115352834612052396393346969231325960201/2812500000000000000000000000000000000000
```

I also ran, without optimization:

```sh
python3 -B ../../continuous/general-inactive-collapse/verify_fixed_live_collapse.py
python3 -B ../breaker/verify_witnesses_k8_9_10.py
```

The first reported 45,472 literal comparisons, 150 exact signed telescopes, and the earlier `1/24 1/38 1/65 1/148` floors. The second reported exact canonical score `[1,1]` and successful primal audits for the 8-, 9-, and 10-cost witnesses.

By contrast, this command is **unsafe**:

```sh
python3 -O -B verify_mass.py
```

It exits zero and prints the same two `PASS` lines with all assertions removed. Add the following near the top of [verify_mass.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/general-lab/verify_mass.py) to prevent a false replay certificate:

```python
if not __debug__:
    raise RuntimeError("run without -O")
```

## 1. Support counts and actual versus comparison odds

The support-count mapping is correct. In this repository, nine seller costs means \(0=c_0<\cdots<c_8\): zero plus eight positive ranks. Thus:

| Inactive positive ranks | Live positive ranks `m` | Support after collapse | Appropriate unrestricted lower |
| ---: | ---: | ---: | --- |
| 1 | 7 | 8 costs | eight-cost theorem |
| 2 | 6 | 7 costs | seven-cost theorem |

There is no off-by-one error in `verify(7,...,56)` and `verify(6,...,26)`.

The exact nine-cost witness replay gives

\[
 K<\frac{817566823906909671/10^{18}}{1-817566823906909671/10^{18}}
 =4.481459137069066\ldots<T=4.48146,
\]

with gap approximately \(8.62930933\times10^{-7}\). Hence using the actual attained odds cap `K≤T` is valid and conservative.

For the shorter-support comparison odds, the published rational welfare lower pins give

\[
 S_{8,*}=\frac{81961228086382037/10^{17}}{1-81961228086382037/10^{17}}
 =4.5436146362329275\ldots>4.5436,
\]
\[
 S_{7,*}=\frac{82224527686805553/10^{17}}{1-82224527686805553/10^{17}}
 =4.625729558014141\ldots>4.625.
\]

Both exceed `T`. Therefore `S=4.5436` and `S=4.625` are conservative lower comparison odds, and `g=1-T/S` is positive. The proof keeps the actual nine-cost odds `K` distinct from the shorter unrestricted comparison odds `S`; it does not substitute a diagonal-only lower bound.

Sources checked: [FIXED_LIVE_COLLAPSE.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/continuous/general-inactive-collapse/FIXED_LIVE_COLLAPSE.md), [eight-cost unrestricted result](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab/order-split-witness-cap/README.md), [seven-cost sharp result](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/seven-cost/SHARP.md), and [witness replay](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/breaker/verify_witnesses_k8_9_10.py).

## 2. The `n(b)` relaxation and AM–GM step

Write \(X=T-a\) and \(Y=D=C_0-1-a\). From

\[
 d=C-1-z+\mu,\qquad C\ge C_0,\qquad z\le(1-b)a,\qquad \mu\ge0,
\]

the claimed \(d\ge D+ab\) follows. Physical live mass gives \(a>0\), hence \(D>0\).

At a selected maximizer \(u\le b\) of \(n(b)>0\), the prefix recursion gives \(Qun(b)\le KL(u)-d\). The level bounds used in MASS are correct:

- one inactive rank: \(L(u)=Qu\), so
  \[
  n(b)\le T-\frac d{Qu}\le T-\frac db
  \le T-a-\frac Db,
  \]
  because \(Qu\le b\);
- multiple inactive ranks: \(L(u)\le u\), since only the prefix seller mass contributes below \(b\), so with \(p=Q\),
  \[
  p n(b)\le T-\frac du\le T-\frac db
  \le T-a-\frac Db.
  \]

Positivity of \(n(b)\) therefore gives \(X>Y/b\). Since \(0<b<1\) and \(Y>0\), this also gives \(X>Y\), so both square roots in \(H(a)\) are real and their difference is positive on the physical domain.

The final AM–GM relaxation is algebraically sound:

\[
 (\sqrt X-\sqrt Y)^2-\left(X-\frac Yb\right)(1-b)
 =Xb+\frac Yb-2\sqrt{XY}\ge0.
\]

Together with \(z/C\le(1-b)a/C_0\), this proves

\[
 p n(b)z/C\le \frac a{C_0}(\sqrt X-\sqrt Y)^2=H(a).
\]

No ordering of the live hazards is used. The selected-argument argument also addresses the main potential `n(b)` objection: the raw recurrence is evaluated at a maximizer, child scores are bounded by envelope monotonicity, and \(u\le b\) is essential to both level bounds.

Sources checked: [PREFIX_SCORE_LEAKAGE.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/continuous/general-inactive-collapse/PREFIX_SCORE_LEAKAGE.md), [LIVE_BLOCK.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/LIVE_BLOCK.md), and [EXPOSURE.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/EXPOSURE.md).

## 3. Strict collapse floor and the `p` conversion

FIXED_LIVE_COLLAPSE §3 gives, at comparison odds `S`,

\[
 J_0\ge\frac{S-K}{S}(C+dW),\qquad
 J_0\le n(b)\eta(z-QcW).
\]

Here `W>0` by high equality: inactive ranks contribute zero, so some live positive-gain branch must carry positive score. This is stated explicitly in [PREFIX_LEAKAGE.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/continuous/general-inactive-leakage/PREFIX_LEAKAGE.md). Also `d>0` and `S>T≥K`. Consequently `dW>0`, and with \(g=1-T/S\),

\[
 gC<J_0\le n(b)\eta z,
\qquad\text{hence}\qquad
 \eta>\frac{gC}{n(b)z}.
\]

Combining this with \(p n(b)z/C\le H(a)\) gives \(\eta>gp/H(a)\), or \(\eta/p>g/H(a)\). Thus:

- one inactive rank, \(p=1\): \(\eta>g/H(a)\);
- two inactive ranks, \(p=Q=1-\eta\): \(\eta/(1-\eta)>g/H(a)\), equivalently \(\eta>g/(g+H(a))\).

The strict `dW` premise is therefore valid, but MASS should cite the `W>0` argument rather than leaving it implicit.

## 4. Domain and closed-interval coverage

The reduction to \(0\le a<2\) is valid, although MASS omits one linking sentence. LIVE_BLOCK's radial identity implies

\[
 C/Q<K+1.
\]

Since \(Q\le1\), \(K\le T\), and \(C_0\le C\),

\[
 C_0\le C\le C/Q<K+1\le T+1.
\]

On \(0\le a<m\), \(C_0(a)=(1-a/m)^{-m}\) is strictly increasing. At \(a=2\),

\[
 C_0(2)=(7/5)^7> T+1\quad(m=7),\qquad
 C_0(2)=(3/2)^6> T+1\quad(m=6).
\]

Therefore \(C_0<T+1\) forces \(a<2\). Individual hazards below one also ensure \(a<m\), so no undefined branch of \(C_0\) is omitted.

The script's 2,000 intervals

\[
 [i/1000,(i+1)/1000],\qquad i=0,\ldots,1999,
\]

cover all of \([0,2]\), with shared endpoints included twice. Its endpoint directions are conservative:

- right endpoint for the numerator `a`;
- left endpoint for `C0`, maximizing `1/C0`;
- left endpoint for `T-a`, maximizing the first radicand;
- left endpoint for `D`, minimizing the subtracted second radicand.

`D` is nondecreasing because \(D'=C_0/(1-a/m)-1\ge0\), with strict increase for \(a>0\). Clipping the radical difference at zero before squaring is valid on the physical domain \(X>Y\): an interval whose upper difference is nonpositive contains no physical point, and otherwise the positive physical difference is at most that upper difference.

For `down(x)=isqrt(int(x*10**20))/10**10`, exact integer arithmetic gives

\[
 \operatorname{down}(x)\le\sqrt x<\operatorname{down}(x)+10^{-10}\qquad(x\ge0).
\]

Thus `down(T-a)+10^(-10)` is an upper bound for the first radical and `down(D)` is a lower bound for the second. I also checked this enclosure on 20,000 random exact rationals with no failure.

As a separate diagnostic, 2,000,001 dense evaluations of the unrelaxed scalar \(H(a)\) stayed below the exact interval maxima and peaked near `a=0.4092054` (`m=7`) and `a=0.4046882` (`m=6`). This numerical check is not a substitute for the closed cover, but it found no missed peak or endpoint-direction error.

## 5. Exact final margins and comparison with the earlier floors

Let `B` denote the script's maximum interval upper bound. The exact fractions printed by the replay evaluate as follows:

| Case | `g` | `B` | Resulting continuous floor | Reciprocal | Claimed | Next integer |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| one, `m=7` | 0.013676379963024914 | 0.7580586524265556 | \(\eta>g/B=0.018041321630254657\) | 55.4283117664 | \(1/56\): pass | \(1/55\): fail |
| two, `m=6` | 0.031035675675675677 | 0.7521254523065075 | \(\eta>g/(g+B)=0.039628723345397875\) | 25.2342219376 | \(1/26\): pass | \(1/25\): fail |

For one inactive rank, the script proves `B<56g`, with exact margin

\[
 56g-B=0.00781862550283961\ldots>0.
\]

The next test fails: \(55g-B=-0.00585775446018530\ldots\).

For two inactive ranks, under the negation \(\eta\le1/n\),

\[
 \frac\eta{1-\eta}\le\frac1{n-1}.
\]

It suffices to prove \(B<(n-1)g\). At `n=26`, the script's assertion `B*(26/25)<26g` is exactly \(B<25g\), with margin

\[
 25g-B=0.02376643958538437\ldots>0.
\]

The next test fails: \(24g-B=-0.00726923609029130\ldots\). Thus the factor `F(n,n-1)` in the script is correct for the two-rank negation.

The earlier published floors use the coarser collapse estimate. Exact recomputation from [verify_fixed_live_collapse.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/continuous/general-inactive-collapse/verify_fixed_live_collapse.py) gives approximately:

| Case | Earlier continuous floor | Earlier integer | New continuous reciprocal | Approximate strengthening |
| --- | ---: | ---: | ---: | ---: |
| one inactive | \(\eta>1/147.62797\) | \(1/148\) | 55.42831 | \(2.66\times\) |
| two inactive | \(\eta>1/64.75096\) | \(1/65\) | 25.23422 | \(2.57\times\) |

A constant-comparison nuance matters: the earlier `1/65` uses the finer seven-cost rational pin \(S_{7,*}\). Substituting MASS's rounded `S=4.625` into the **old** formula gives only reciprocal `65.06980...`, which does not prove `1/65`. This is not an error in the new `1/26` certificate; it means the old and new comparisons must retain their respective constants.

Both old and new results exclude only sufficiently small **conditional** inactive mass \(\eta=1-Q\). Neither excludes all one- or two-inactive profiles, proves full activation, or determines \(\gamma_9\).

## 6. Quantitative improvements

### Immediately available constant and grid improvements

Using the finer published rational shorter-support pins \(S_{8,*}\) and \(S_{7,*}\), while leaving the published interval maxima unchanged, gives:

| Certificate | One-rank reciprocal | Two-rank reciprocal |
| --- | ---: | ---: |
| Published grid and rounded `S` | 55.42831 | 25.23422 |
| Published grid, finer rational `S` pins | 55.41544 | 25.11548 |
| Independent exact 20,000-interval full `[0,2]` rerun, finer `S` pins | 55.29377 | 25.06192 |

The last row used width `1/10000`, hence 20,000 closed intervals covering `[0,2]`, with the same exact `Fraction` and integer-square-root directions. Its maxima were `B₇=0.756394234547466...` and `B₆=0.7504551649764117...`. Even this refinement does not prove `1/55` or `1/25`; it simply strengthens the continuous floors.

### Retain the exact one-inactive score relation

LIVE_BLOCK gives, below and at the first positive cost,

\[
 n(v)=\max(0,K-M/(qv)).
\]

For exactly one inactive rank, \(b=c_1\), \(Q=1-\eta\), and \(\mu=\eta b\). Since \(n(b)>0\),

\[
 n(b)=K-\frac d{Qb}
 \le T-\frac{a+D/b+\eta}{1-\eta},
\]

where the last display uses \(d\ge D+ab+\eta b\). This is strictly tighter than the audit target's relaxation \(n(b)\le T-a-D/b\). MASS currently loses both the factor `Q` through `Qu≤b` and the exact term \(\mu=\eta b\). A follow-up certificate should retain `a,b,η` and solve the resulting implicit mass inequality instead of eliminating `b` immediately by AM–GM. I did not certify a new integer floor from this refinement.

### Stop discarding same-order positive terms

For multiple inactive ranks, cost ordering gives \(\mu\ge\eta c_1\), yet MASS drops \(\mu\) entirely. It also uses only strict positivity of `dW` and drops the denominator debit `QcW`. Retaining

\[
 C+dW,\qquad z-QcW,\qquad \mu\ge\eta c_1
\]

in a joint interval optimization could materially improve both floors. These terms require certified bounds on `W`, `c`, and `Q`, so they are not automatic one-line substitutions. Other reasonable next steps are rank-resolved score caps for two inactive ranks and the improved nine-cost local witness for a slightly smaller `T`.

## Recommended repairs before citing this as a replay certificate

1. Add a `__debug__` guard to `verify_mass.py`; optimized mode currently prints false `PASS` lines.
2. State `W>0` by high equality in the strict `dW` paragraph.
3. Derive `C0<T+1` explicitly from `C/Q<K+1` before claiming `a<2`.
4. Pass the inactive-case factor explicitly instead of selecting it with `m==6`; the present two calls are correct, but the hard-coded mapping is fragile.
5. If stronger integers are desired, use the finer rational `S` pins and a finer full-domain grid first, then evaluate the exact one-inactive `n(b)` relation and the retained `μ`, `dW`, and `QcW` terms.
