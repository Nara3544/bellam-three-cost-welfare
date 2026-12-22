# Independent review of INTERIOR_TANGENT.md

## Verdict and scope

**No soundness objection found in the new tangent or in the documented 166--172 window constants, under the imported assumptions.** The tangent identity, the positive-part estimate, the aggregation, and the fixed-point comparison directions all re-derive consistently. The objections below concern one incomplete proof explanation, undocumented/ambiguous ancillary constant changes, unasserted source replacements, and replay claims that were not independently run.

Reviewed the latest 51-line `INTERIOR_TANGENT.md`, `interior_tangent.py`, and `verify_166.py`. Imported cutoff, weight, root, and helper correctness is treated as assumed as requested. I used read-only source inspection, sequential string-count checks, and independent exact `Fraction` arithmetic on the affected scalar guards. I did not execute either verifier, compile generated code, replay projected data, mutate git, or delegate.

## 1. Independent tangent derivation

Let `f(u)=u/(1+u)^2`, with `0<=u<=D<=1` and `v=floor(4D/5)` on the fixed-point grid. Then

    f'(u)=(1-u)/(1+u)^3
    f''(u)=2(u-2)/(1+u)^4 < 0.

Thus `f` is concave on the relevant interval, and its tangent at `v` is an upper bound:

    f(u) <= f(v)+f'(v)(u-v).

Multiplying by `(1+v)^3` gives exactly the note's identity:

    (1+v)^3 f(u) <= v(1+v)+(1-v)(u-v)
                  = 2v^2+(1-v)u.

So `INTERIOR_TANGENT.md:3-7` is correct, including the direction of the inequality.

Put `c=x0-D` and `S=(T+c)_+`, where `T=(t-x0)_+`. The imported cutoff bound and the tangent give, on retained nodes,

    (1+v)^3 f(u) <= A-bS

when `A>=2v^2+(1-v)D` and `0<=b<=(1-v)D/P`; the additional condition `24b<=A` is used below. Multiplication by `T>=0` gives the left side of the note's displayed estimate.

For the square step, the note's citation of `(T-4)^2>=0` is sufficient when `T+c>=0`, but not by itself when the positive part is inactive. The full check is:

* If `T+c>=0`, then `S=T+c` and

      TS-(8+c)T+16 = T(T+c)-(8+c)T+16 = (T-4)^2 >= 0.

* If `T+c<0`, then `S=0`. The imported iteration gives `0<=x0<=D<=1`, hence `-1<=c<=0`, `0<=T<-c<=1`, and `8+c>0`. Therefore

      (8+c)T-16 < (8+c)(-c)-16 = -(c+4)^2 <= 0,

  so `TS=0 >= (8+c)T-16` in this case as well.

Consequently, in both cases,

    AT-bTS <= (A-b(8+c))T+16b,

which is `INTERIOR_TANGENT.md:14`. The inequality is valid; the explanation at line 16 is incomplete rather than wrong.

For aggregation, write `Bcoef=A-b(8+c)`. Since `c<=0` and `A>=24b`,

    Bcoef-16b = A-b(24+c) >= 0.

Thus the linear bound is nonnegative for omitted nodes. Using the imported sum bound `Sigma wT<=J_hi-H-x0W` and the imported total-weight identification, the H-dependent part is

    Bcoef(J_hi-H-x0W)+16bH
      = Bcoef(J_hi-x0W)+(16b-Bcoef)H.

Its H coefficient is `16b-Bcoef=-A+b(24+c)<=0`, so substituting the lower bound `H>=M` is conservative. With `E=J_hi-M-x0W`, the result is

    Bcoef E+16bM
      = AE-b((8+x0-D)E-16M),

and hence the necessary condition at `INTERIOR_TANGENT.md:22` follows after multiplying by the imported `R(1+M)` and `kappa` normalization. The same identity shows the right bracket is `Bcoef E+16bM>=0` for the checker’s positive `E` and nonnegative `M`.

## 2. `interior_tangent.py` audit

The insertion at `interior_tangent.py:6-20` matches the derivation in both languages:

* `pivot=4*L/5` and `pivot=4*L//5` implement the nonnegative fixed-point floor.
* `intercept=2*mu(pivot,pivot)+mu(L,U-pivot)` rounds `A` upward.
* `rate=min(intercept/24,dd(md(L,U-pivot),P))` (and the Python `//` equivalent) rounds `b` downward and enforces `24b<=A`.
* `upper=mu(intercept,E)-md(rate,saving)` rounds the `AE` term upward and the subtracted saving downward. With the imported meaning of the already rounded-down positive `saving`, this is a conservative upper bound for the right bracket.
* The nested `md` calls on the left round `(1+v)^3 R(1+M)` downward, while `mu(B-U,upper)` rounds the right side upward. Rejecting only on `left>right` is therefore conservative.
* The new block is inserted before the original `E-=md(slope,saving)` statement, and the original test remains after it. It therefore uses the intended pre-subtraction `E` and does not replace the old test.

The anchor assertion at line 5 requires one C++ and one Python insertion site. No identifier collision with `pivot`, `intercept`, `rate`, or `upper` was found in the insertion context. This conclusion assumes the imported `P>0`, `0<=x0<=D<=1`, `E>0`, and nonnegative mass/weight invariants; those are also needed by the displayed derivation.

## 3. `verify_166.py` window-constant audit

A read-only sequential pass over the replacements at `verify_166.py:5-19` found every asserted source count equal to its expected count. The post-loop prefix replacements and the principal execution anchors also occur with the expected counts. The mapping to the note is:

| Note parameter | Code substitution | Result |
|---|---|---|
| 166--172 costs | `214..226` -> `166..172` | matches |
| 165 chord steps | `213,g0` -> `165,g0` | matches |
| kappa=4.060 | `4055` -> `4060`; `5055` -> `5060` twice | matches; the latter tracks `B=kappa+1` |
| n=172 | `226` -> `172` three times | matches |
| 2n=344 | `452` -> `344` four times | matches |
| shifts .0605/.055 | `47000000` -> `60500000` twice, `470,10000` -> `605,10000`; `425,10000` -> `550,10000` | matches |
| delta<=.022 | `170,10000` -> `220,10000`; `17000000` -> `22000000` | matches |
| below 20: .094 | `73,1000` -> `94,1000`; `73000000` -> `94000000` | matches |
| 20--24: .0575 | `444,10000` -> `575,10000`; `44400000` -> `57500000` | matches |
| reduced error .0565 | `437,10000` -> `565,10000`; `43700000` -> `56500000` | matches |
| r_lo threshold .0173 | `133,10000` -> `173,10000`; `13300000` -> `17300000` | matches, including the explicit `F()`/`>=` prefixes at line 20 |
| coarse floor at 36: .104 | `36:105` -> `36:104` and `36,165,105` -> `36,165,104` at line 95 | matches |

The error literals at lines 7-9 are added errors in units of `1/100000` after `scale()` changes the multipliers at lines 102-107. Adding the imported base errors gives the note’s totals exactly:

| Band end | Base | Added literal | Total |
|---|---:|---:|---:|
| 24 | .03 | 3067/100000 = .03067 | .06067 |
| 29 | .03 | 3884/100000 = .03884 | .06884 |
| 30 | .01 | 4498/100000 = .04498 | .05498 |
| 32 | 0 | 4614/100000 = .04614 | .04614 |
| 36 | 0 | 3691/100000 = .03691 | .03691 |

The projected price map at lines 108-112 retains .60 at band 24 from the imported table and sets .71/.84/.87/.91 at 29/30/32/36 in both integrations. The [33,36] split is also present in both paths: line 115 changes the added error to `1800` when `L>=33*Q`, and lines 120-121 apply `.018` under `md(p,U+k)>=32*U`. This matches the stated one-sided test and the closed-endpoint convention inherited from ABOVE_COST.

Independent exact arithmetic on the affected scalar guards passed. In particular, the tight cap guard evaluates to `4.059884894405933... < 4.060`; the legacy `.065` guard has left side `.063386598102...`; the `.0565`, `.0575`, and `.094` guards have left sides `.05643`, `.05742`, and `.0935`; and the `.0173` threshold guard has left side `.022449725472... > .022`. These are arithmetic checks only, not a chord-witness or projected-data replay.

## 4. Findings and objections

### O1 (documentation, low severity): the positive-part proof skips a case

`INTERIOR_TANGENT.md:16` says the last step follows from `(T-4)^2>=0`. That identity covers only `T+x0-D>=0`. The inactive case `T+x0-D<0` requires the additional `c=x0-D` argument given in section 1. The inequality itself is true under the imported `0<=x0<=D<=1`; this is a request to complete the proof text, not a counterexample.

### O2 (documentation): an additional `.050 -> .065` constant change is not listed

`verify_166.py:12` changes `500,10000` to `650,10000`, which relaxes the legacy linear-bound assertion from `.050` to `.065`. This is separate from the two documented shift allowances and from the five projected error totals. Independent arithmetic shows the substituted guard passes, so this is not a soundness finding, but the note should disclose the ancillary change as earlier window notes do.

The `5055 -> 5060` edits are reasonably read as the `B=kappa+1` companion to the documented kappa change, but they are also not explicitly named in the application paragraph.

### O3 (documentation ambiguity): “Later rows are unchanged” needs a baseline

`verify_166.py:96` changes the 42/48 floors from `.087/.075` to `.086/.074` relative to the original `verify_tangent_price.py` literals. A diff against `verify_above.py` shows that these are inherited ABOVE_COST edits, not new changes unique to this window. Thus line 38 is accurate if “later rows” means later rows **relative to ABOVE_COST**, especially the projected error rows, but it is misleading if read relative to the original baseline. Naming the baseline or saying “later projected error rows” would remove the ambiguity.

### O4 (robustness): several load-bearing `scale()` replacements have no count assertion

The main replacement loop checks counts, but the floor edits at lines 95-96 and the price/error injection edits at lines 109-112 use bare `str.replace`. The current direct source texts contain the expected literals in the intended branch, so I found no present mismatch. On future source drift, however, these edits can silently do nothing while the verifier continues with different constants. Branch-aware count assertions would make the window audit fail loudly, consistently with the main loop.

### O5 (verification scope): replay and exclusion claims remain unverified here

The commands and numerical claims at `INTERIOR_TANGENT.md:40-51` -- 534 intervals, 144024 cells, minimum margin 2417327 trillionths, chord excess 39729671 trillionths, the nine C++ box counts, the depth-guard statement, and the conclusion that the inactive case is excluded -- were not replayed or independently executed for this review. They should be read as the author’s reported results, not as findings independently confirmed by this review.

## Conclusion

The new interior tangent is algebraically sound under the stated imported assumptions, and the C++/Python insertion uses conservative rounding directions. The documented window parameters and error totals map to the current source substitutions, with all checked replacement counts matching. I have no mathematical objection to the tangent or a confirmed window-constant mismatch. The remaining objections are O1--O5 above, principally proof/documentation completeness, meta-patch robustness, and the explicitly unrun replay claims.

Reviewed snapshot SHA-256:

    INTERIOR_TANGENT.md  46360b993020d1f4fa92f3abe18b1d030005075dd176fbcb43bdd72f39f304ca
    interior_tangent.py  b305da9c56a3846420e94671c328323be08b77e9bdeea60d0182758407394c49
    verify_166.py        bf740068e275eba9bc0cd1dbdb53e51eab8cdca6eb0ff464a85a4db64ed19623
