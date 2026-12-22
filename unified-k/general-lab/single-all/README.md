# No attaining seller has exactly one inactive positive rank, for every k ≥ 9

**Status.** Computer-assisted and conditional on the inherited lemmas listed
in section 4. A separate [AI audit](AUDIT.md) re-derived the steps below and
reproduced all 216 pieces. It has had no external peer review. This excludes
the case of exactly one inactive positive rank (l=1). It does not treat l≥2,
the fully active reduction, or the value of any individual guarantee.

## 1. Result

Let k≥9 and take an attaining adverse pair at the actual odds K=γ_k/(1−γ_k).
Then the number of inactive positive ranks is not one.

If l=1, LIVE_BLOCK puts a high contact at c₁, so Y₁≥max_{i>1}Y_i.
STRICT_RECORD excludes strict inequality. Equality is a shared maximum with
N=k−2 live suffix ranks, and the SHARED and WEIGHTED tests below exclude it on
9/40<t<14/25, which contains every admissible t=log(1/F₁).

The tie correction in WEIGHTED needs the first suffix child to sit at c₁ even
when Y₂<Y₁=Y_j for a later j. This needs no activation hypothesis and no bound
on N. At reserve c₁ the bids c₁ and c_j tie and the adverse rule picks c₁, so
rank 2 is missed. For a reserve r in (c₁,c₂) the bid r earns (1−r)F₁<(1−c₁)F₁,
while c_j still earns (1−c₁)F₁. So every optimal bid is at least c₂ and serves
rank 2. Hence the cutoff is exactly c₁, where E(c₁)=q c₁. This is Finding 1 of
the [single-nine audit](../single-nine/AUDIT.md).

The k=9 case was already covered by [single-nine](../single-nine/README.md).
The new part is k≥10, including the 10–11 band whose joint cover in
[uniform-single-central](../uniform-single-central/README.md) was unfinished.

| k | N at most | odds cap | weighted nodes | shared nodes |
|---|---:|---:|---:|---:|
| 9 | 7 | 4.48146 | 27,874,276 | 249,796 |
| 10 | 8 | 4.433 | 9,967,778 | 156,918 |
| 11 | 9 | 4.396 | 5,639,854 | 122,922 |
| 12 | 10 | 4.364 | 3,071,308 | 99,650 |
| 13–14 | 12 | 4.337 | 6,066,778 | 109,134 |
| 15–17 | 15 | 4.295 | 3,576,730 | 91,652 |
| 18–23 | 21 | 4.250 | 2,525,914 | 80,146 |
| 24–40 | 38 | 4.195 | 1,291,870 | 64,966 |
| ≥41 | all | 4.129 | 623,988 | 52,588 |

All 216 closed t pieces return PASS with one-ulp outward rounding. WEIGHTED
covers [45/128,13/32] and SHARED covers [7/32,45/128] and [13/32,9/16].
STRICT has no N in it, so its single run at cap 4.48146 in single-nine
(`PASS 296035`, reproduced) serves every row.

## 2. One source for all counts

[make_sources.py](make_sources.py) rewrites each N-dependent term of the
reviewed k=9 sources in V=1/N and checks that no N is left. In a band we use
V=1/N_max, and V=0 in the last band. Every term is weakest at the largest N:

- L_N=t−t²V/2+t³V²/6 has V-derivative −t²/2+t³V/3<0 for t<1, V≤1/7. So the
  upper bound L_N increases to t and the gain t−L_N in δ decreases to 0.
- (1−2V)/(1−V), (1−2V)/4 and (1−V)/2 decrease in V. The first two multiply
  nonnegative terms of the upper bound on G. The third enlarges the
  denominator in the lower bound H≥a/den.
- c_N is the maximum of c_{N−1}p²+h_N(1−p)p, whose value at p=1 is c_{N−1}.
  So c_N increases, and c_N≤h_N/2<1/4. D_N=(1−V)(1−2V)/6 increases to 1/6.
  FINITE_GAIN's fraction increases in both, so rounding them up is safe.
- I²V/2 is a nonnegative addition to the lower bound on H.
- The tie bonus is λaV−(5/9)λ²(1−V). For fixed λ≥0 it increases in V, and
  the λ chosen at V_min stays admissible for larger V. FINITE_GAIN permits
  every λ in [0,min(1,s²/[R(1+R)])]. The program uses at most the vertex
  9aV/(10(1−V)). At V=0 the bonus is zero. The constant 5/9 needs
  1−t/N>9/10, which holds for t≤13/32 and N≥7.

[verify_counts.py](verify_counts.py) checks these directions, the band tiling
and the rounded constants exactly.

## 3. Odds caps

The k=9 and k=10 caps come from the exact primal witnesses in
`unified-k/breaker`. The others come from [witnesses.json](witnesses.json):
explicit staircase hazards checked by the directed construction of
CHORD_WITNESS. A witness at the first k of a band bounds the whole band
because K_k is strictly decreasing (ADJACENT).

## 4. Inherited inputs

Attainment and strict decrease (ADJACENT), LIVE_BLOCK, INACTIVE_STATIONARY,
INACTIVE_BYPASS, STRICT_RECORD, SHARED_RECORD, FINITE_GAIN, WEIGHTED_PENALTY
and the RECORD_* range lemmas. SHARED_RECORD, WEIGHTED_PENALTY and the
constants of FINITE_GAIN are written for k=8. The single-nine audit checks
their k=9 form, and section 2 with the audit here carries them to general N.
The inherited lemmas are scope-checked for k≥9, not re-proved. They use odds
at most 91/20 and supply 9/40<t<14/25, 1/200<c<3/25, u<13/50 and 1<H<128. The
directed arithmetic contract is that of single-nine.

## 5. Why the joint 10–11 cover could not finish

That run combined the cap of k=10 (4.433) with the count of k=11 (N=9). At
fixed t, minimising the least cap at which a point survives all tests gives
about 4.4228 near t=0.37827, c=0.03728, u=0.02616, H=1.9507, y=1.2831. This
is below 4.433, so surviving points exist for roughly 0.3728<t<0.382 and no
subdivision can close that box. This is a floating-point diagnostic. It is
not used in the proof. The same diagnostic gives these thresholds:

| N | 7 | 8 | 9 | 10 | 12 | 20 | 40 | ∞ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| least surviving cap | 4.497 | 4.456 | 4.424 | 4.401 | 4.361 | 4.288 | 4.235 | 4.181 |

This also corrects the outlook in [uniform-single](../uniform-single/README.md):
the limit N→∞ closes once the cap is below about 4.18.

## 6. Reproduce

Python 3.10+ and clang++; about two minutes on five cores.

    python3 -B make_sources.py --check
    python3 -B verify_counts.py
    python3 -B verify_caps.py
    python3 -B run_cover.py --fresh
