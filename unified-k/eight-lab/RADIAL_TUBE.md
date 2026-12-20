# RADIAL_TUBE — an all-scale seven-hazard tube on the CENTER–mixed segment

**Status: FINITE EXACT CERTIFICATE.**  Ten closed boxes prove a positive-width
seven-hazard tube around the whole segment from rounded CENTER to the
DIAG_BRIDGE mixed-direction probe, at every scale `x∈(0,1)`.  The target is
odds `K*=204903/45097`, equivalently welfare `819612/1000000`.  This is a
diagonal-family certificate, not a global eight-cost or off-diagonal proof.
No git or delegation was used.

## 1. Theorem and coordinates

Use polynomial coordinates `(a_1,…,a_7,s)`, where `s=1-x` and `x` is the
common positive-profit parameter.  The segment endpoints are

```
c = (119/2500, 299/5000, 173/2500, 761/10000,
     813/10000, 429/5000, 449/5000, 833/10000),

p = (4628405, 5774758, 6655780, 7304271, 7801693, 8212345,
     11112145, 8306719)/10^8.
```

Thus `p` is the mixed probe converted from `(a,x)` to `(a,s)`; its original
last coordinate is `x=91693281/10^8`.  Put

```
Delta = p-c,                 gamma(t) = c+t Delta,       0≤t≤1,
a(t)   = (gamma(t)_1,…,gamma(t)_7).
```

The exact certificate proves:

> For every `t∈[0,1]`, every seven-hazard vector `a` with
> `max_i|a_i-a(t)_i|≤1/100000`, and every `x∈(0,1)`, the diagonal welfare at
> `(a,x)` is strictly greater than `819612/1000000`.

All hazard vectors in this tube are contained in the certified open-cube
hazard boxes below; §3 shows that each corresponding radial minimizer lies in
the associated full eight-coordinate box.  This is not merely a statement at
the scale `x=1-gamma(t)_8`: for each fixed hazard vector in the tube, it
includes the global minimum over all scales.

The proof uses two existing analytic ingredients:

* [DIAG_TANGENT_CUT2 §2](DIAG_TANGENT_CUT2.md#2-early-proof-and-conditions)
  gives the global open-cube tangent inequality.  With the cap-20 anchors at
  `c`, the cleared polynomial is `N_T=Q_T(1-F+cut2_tan)`.  On the open cube,
  `Q_T>0` and `N_T>0` imply `B_ret-K*L_ret>0`, hence diagonal welfare above
  `K*/(1+K*)=819612/1000000`.
* [TRUE-RADIAL §4](../../continuous/rate/TRUE-RADIAL.md#4-the-level-crossing-and-a-unique-minimizer)
  gives, for every fixed `a∈(0,1)^7`, a unique radial minimizer.  With
  `r=(1-x)/x`, `K=B/L`, and the flow numerator `N_r`, define
  `X=N_r'G-N_rG'=G^2K'`.  Then `X<0` before the minimum and `X>0` after it.
  [DIAG_RADIAL_BRACKET §§2–4](DIAG_RADIAL_BRACKET.md#2-coordinates-and-factored-rowedge-flows)
  supplies the exact outward fixed-radius hazard-box enclosure used here.

No stationarity in any hazard coordinate is assumed.

## 2. Ten subdivided boxes with variable scale endpoints

Set

```
eta = 1/100000                 (the proved hazard-tube radius)
h   = 1/20                     (half-length in t)
xi  = 1/1000                   (halfwidth in x, and equally in s)
I_k = [k/10,(k+1)/10],         t_k=(2k+1)/20,       k=0,…,9.
```

The scale centers use the deterministic affine search rule

```
mu(t) = (1-t) mu_0 + t mu_1,
mu_0 = 916688931/1000000000,
mu_1 = 114486943/125000000.
```

These two constants are **search choices only**.  They are rounded root
estimates used to place boxes; no root location is assumed in the proof.
For box `k`, write `mu_k=mu(t_k)` and define

```
C_k     = (a(t_k), 1-mu_k)                 in (a,s) coordinates,
R_{k,i} = eta + |Delta_i| h                for i=1,…,7,
R_{k,s} = xi,
H_k     = prod_{i=1}^7 [a(t_k)_i-R_{k,i}, a(t_k)_i+R_{k,i}],
B_k     = H_k × [1-mu_k-xi, 1-mu_k+xi].
```

The two scale endpoints in `x` are

```
x_k^- = mu_k-xi,       x_k^+ = mu_k+xi,
r_{k,L} = (1-x_k^+)/x_k^+,       r_{k,U} = (1-x_k^-)/x_k^-.
```

They vary from box to box through `mu_k`.  Within one closed `t` subinterval
they are deliberately held fixed, so one uniform sign certificate applies to
every `t` in that subinterval; no interpolation of signs in `r` is needed.
The corresponding `s` interval of `B_k` is exactly
`[1-x_k^+,1-x_k^-]`.

### 2.1 Exact tube containment

For `t∈I_k`, `|t-t_k|≤h`.  If `max_i|a_i-a(t)_i|≤eta`, then for every hazard
coordinate

```
|a_i-a(t_k)_i|
  ≤ |a_i-a(t)_i| + |t-t_k| |Delta_i|
  ≤ eta + h |Delta_i| = R_{k,i}.
```

Consequently the entire radius-`eta` hazard tube over `I_k` is contained in
`H_k`.  The replay checks the equivalent endpoint maximum exactly, using
convexity of the absolute value of an affine function, and checks that every
`B_k` is strictly inside `(0,1)^8`.  The ten claimed intervals touch at their
closed endpoints and cover `[0,1]` without a gap.

### 2.2 Taylor and radial certificates

For each `B_k`, the exact DAG expansion of `N_T` is computed around `C_k`
with radii `(R_{k,1},…,R_{k,7},xi)`.  At order two, the cube-aware sufficient
quadratic tests of [DIAG_TAYLOR_COVER §2](DIAG_TAYLOR_COVER.md#2-method)
are used, including the exact uniform remainder bound.  If those tests do
not give a positive floor, the original orthant-debit checker of
[DIAG_TAYLOR_DAG](DIAG_TAYLOR_DAG.md) is tried at higher order.  The selected
floor is a lower bound for `N_T` on the whole closed box, not a point sample.
The clearing factor `Q_T` is separately enclosed by outward interval
arithmetic and has strictly positive lower endpoint on every box.

At the two exact radii `r_{k,L}` and `r_{k,U}`, `box_flow_mean` evaluates the
direct and centered mean-value outward enclosures of `X` over all of `H_k`.
The required strict signs are

```
X(H_k,r_{k,L}) < 0,       X(H_k,r_{k,U}) > 0.
```

The table displays rounded diagnostics only.  The exact rational centers,
radii, endpoints, floors, remainders, `Q_T` intervals, and direct/mean `X`
endpoints are in [radial_tube_results.json](radial_tube_results.json).

| k | `t_k` | selected order | floor `N_T` | lower `Q_T` | `x_k^-` | `x_k^+` | `-hi X(r_{k,L})` | `lo X(r_{k,U})` |
|---:|:---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 1/20 | 3 | +6.712286760952e-10 | 7.731059589974e-4 | 0.915649261650 | 0.917649261650 | 1.230431153424e-2 | 1.258815023819e-2 |
| 1 | 3/20 | 2 | +4.623511174356e-10 | 7.578383260997e-4 | 0.915569922950 | 0.917569922950 | 1.199254158736e-2 | 1.284477021778e-2 |
| 2 | 1/4 | 2 | +3.023117992983e-8 | 7.428383213207e-4 | 0.915490584250 | 0.917490584250 | 1.175145730338e-2 | 1.303192560352e-2 |
| 3 | 7/20 | 2 | +8.227677856432e-8 | 7.281018440349e-4 | 0.915411245550 | 0.917411245550 | 1.158140332006e-2 | 1.314926433118e-2 |
| 4 | 9/20 | 2 | +1.525981332199e-7 | 7.136248473957e-4 | 0.915331906850 | 0.917331906850 | 1.148273171919e-2 | 1.319642688507e-2 |
| 5 | 11/20 | 2 | +2.395343097942e-7 | 6.994033377505e-4 | 0.915252568150 | 0.917252568150 | 1.145580223116e-2 | 1.317304609456e-2 |
| 6 | 13/20 | 2 | +3.426943586354e-7 | 6.854333740609e-4 | 0.915173229450 | 0.917173229450 | 1.150098244587e-2 | 1.307874692510e-2 |
| 7 | 3/4 | 2 | +4.612789372650e-7 | 6.717110673278e-4 | 0.915093890750 | 0.917093890750 | 1.161864802758e-2 | 1.291314626356e-2 |
| 8 | 17/20 | 2 | +5.933656151667e-7 | 6.582325800214e-4 | 0.915014552050 | 0.917014552050 | 1.180918293820e-2 | 1.267585269767e-2 |
| 9 | 19/20 | 2 | +7.390386003759e-7 | 6.449941255163e-4 | 0.914935213350 | 0.916935213350 | 1.207297966447e-2 | 1.236646628959e-2 |

The first box records a failed order-two attempt with floor
`-4.4437675655351065e-9`, followed by the passing original order-three
check.  Thus the higher-order fallback is explicit, not hidden.  The smallest
selected floor is box 1's `+4.623511174355862e-10`; the smallest displayed
`Q_T` lower endpoint is box 9's `0.0006449941255162658`.  These are cleared
polynomial units, not welfare increments.

The new scale halfwidth is substantially larger than the scale radii in the
previous thick moving-box run.  That run's largest last-coordinate radius was
`73281/500000000≈0.000146562`; here `xi=1/1000`, an exact factor
`500000/73281≈6.82305` larger.  Nine boxes use the new cube-aware quadratic
certificates at this enlarged width.  The first uses order three because its
order-two remainder was too large.

## 3. Why the signs prove every scale

Fix a tube point `(t,a)` and choose `k` with `t∈I_k`.  By §2.1, `a∈H_k`.
For this fixed `a`, let `r_0(a)` be the unique minimizer from TRUE-RADIAL and
let `x_0(a)=1/(1+r_0(a))`.

1. The uniform negative enclosure at `r_{k,L}` gives `r_{k,L}<r_0(a)`.
2. The uniform positive enclosure at `r_{k,U}` gives `r_0(a)<r_{k,U}`.
3. Since `x=1/(1+r)` is strictly decreasing,
   `x_k^-<x_0(a)<x_k^+`.
4. Therefore `(a,1-x_0(a))` lies in `B_k`.  The positive Taylor floor and
   positive `Q_T` enclosure apply at that point, so the global tangent chain
   gives welfare strictly above `819612/1000000` at `x_0(a)`.
5. `x_0(a)` is the global minimum over `x∈(0,1)` for these fixed hazards.
   Hence every other scale has welfare at least that minimum, and therefore
   also strictly above the target.

The argument uses one box per point and does not interpolate between the two
endpoint hazard boxes, between Taylor models, or between radial signs.  The
closed interval chain covers both `t=0` and `t=1`.

## 4. Exact replay and artifacts

Run from this directory with assertions enabled (the recorded run used the
available Python 3.9.6, standard library only, one process):

```sh
set -o pipefail
python3 -B radial_tube_main.py 2>&1 | tee radial_tube_run.log
python3 -B radial_tube_verify.py 2>&1 | tee radial_tube_verify.log
```

The constructor recomputes all ten certificates and writes only
`radial_tube_results.json`.  The verifier reloads that file, rebuilds every
box from its recorded `t` and the exact search constants, and recomputes:

* every Taylor attempt, including the failed order-two attempt on box 0;
* every selected floor, remainder, `Q_T` interval, and center polynomial
  identity;
* every direct and centered radial enclosure and both strict signs;
* all affine tube-containment inequalities, open-cube bounds, scale endpoint
  identities, and the closed `[0,1]` chain.

Exact point and corner samples are additional diagnostics, not proof steps.
The recorded constructor run took 147.98 seconds; the final verifier run took
135.76 seconds.  Timings and diagnostic floats are not proof inputs.

| file | role |
|---|---|
| [radial_tube_main.py](radial_tube_main.py) | exact constructor and certificate generator |
| [radial_tube_verify.py](radial_tube_verify.py) | reload-and-recompute verifier |
| [radial_tube_results.json](radial_tube_results.json) | exact rational certificate and diagnostic records |
| [radial_tube_run.log](radial_tube_run.log) | constructor execution record |
| [radial_tube_verify.log](radial_tube_verify.log) | successful independent replay record |

For the saved artifact used for this note:

```
RAW_SHA256   b8a56a6a77de32ca7699b4b85b595451152b8c50239c9ba54d295165517e8ea5
PROOF_SHA256 cca3024ad4e145cc8e59ce77f3ea7e77afc7d512ad7c1ad9775d40c4a0a54155
```

`PROOF_SHA256` hashes canonical JSON after removing only `seconds`,
`elapsed_seconds`, and keys beginning `diagnostic_float_`; all exact rational
strings and proof fields remain.  A constructor rerun can change timings and
the raw hash; the canonical proof hash was unchanged across the two recorded
constructor runs, while the verifier recomputed all proof fields.

## 5. Limitations and challenges to other approaches

1. **Scope is one diagonal segment and one hazard tube.**  The proved radius
   is exactly `1/100000` in the seven hazard coordinates around `a(t)` for
   `t∈[0,1]`.  There is no claim for other rays, a full annulus, the rest of
   the candidate domain, boundary faces, off-diagonal sellers, or unrestricted
   `gamma_8`.  All boxes are strictly interior; no `Q_T=0` face argument is
   made.
2. **The scale endpoints are piecewise fixed, not continuously interpolated.**
   They vary with the ten midpoint choices `mu_k`.  Holding them fixed on each
   `I_k` is what makes the uniform `X` signs valid for every `t` in that
   interval.  This is not a claim that one continuous endpoint formula has
   been certified everywhere.
3. **Root estimates are not evidence.**  `mu_0` and `mu_1` only place the
   Taylor boxes.  Removing or changing them requires a new replay.  The proof
   of the minimizer location is exclusively the pair of strict outward `X`
   signs and TRUE-RADIAL's uniqueness theorem.
4. **The endpoint-only scale extension is insufficient here.**
   [diag_scale_extension.py](diag_scale_extension.py) checks the rounded
   center and mixed probe hazard boxes separately.  It does not cover
   intermediate `t`; the ten `H_k` boxes are the new coverage argument.
5. **The previous moving-box join is not an all-scale proof.**
   [DIAG_TAYLOR_COVER](DIAG_TAYLOR_COVER.md) certifies a fixed-scale tube and
   has much smaller last-coordinate radii.  Its boxes cannot simply be reused
   with the radial bracket over the whole segment.  The enlarged, root-guided
   boxes above supply the missing scale intervals.
6. **Higher order alone would not solve the problem.**  A positive Taylor
   floor without radial signs would certify only the displayed scale box.
   Conversely, radial signs without a Taylor certificate would locate a
   minimizer but would not bound its welfare.  Both are required in §3.
7. **Raw interval signs can be too conservative.**  The certificate retains
   and replays both the direct and centered mean-value enclosures, intersecting
   them as in DIAG_RADIAL_BRACKET §4.1.  The earlier naive full-gradient gate
   is not substituted for the radial `X=G^2K'` test; see the finite comparison
   in DIAG_RADIAL_BRACKET §6.
8. **Existing analytic dependencies remain dependencies.**  This note does not
   reprove TRUE-RADIAL, the global tangent inequality, or the canonical-tree
   formulas.  It also does not claim that `eta`, `h`, or `xi` are optimal.
   Larger subdivisions and widths were explored during the search, but failed
   or unresolved exploratory attempts are not represented as impossibility
   theorems.

## Audit and replay contract

The [independent review](AUDIT_RADIAL_TUBE.md) covers the original
verifier. The updated verifier pins the published widths, search
centers, order sequence and canonical proof digest. It also checks
that the first box's quadratic attempt failed before accepting the
cubic result. The raw file digest can change when timings change.
A new mathematical certificate requires reviewing its parameters and
updating the expected proof digest. The verifier shares the Taylor
and radial arithmetic routines with the constructor. The universal
scale conclusion uses TRUE-RADIAL §4.
