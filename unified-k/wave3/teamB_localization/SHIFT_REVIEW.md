# Independent review of SHIFT_PRICE.md, verify_shift_price.py, verify_cap4044.py

**Verdict.** No blocking mathematical or implementation objection found in the requested scope. I independently re-derived the shifted density coefficient, the tail debit, the simultaneous use of the lower bound on Delta, the cap and root-test directions, and the fixed-point rounding directions. All three requested verifiers exited 0 under Python 3.11.15 with assertions enabled; the C++ and Python startup replays agreed exactly in box, cell, and depth counts. This is conditional on the unrestricted result and the inherited WIDER_PRICE, FINITE_GAP, MOMENT_PRICE, and attaining-pair hypotheses, not an independent proof of those upstream results.

## 1. Shifted density bound - verified

Write g=G(1), p=P(1), and f=X/X(1) as in WIDER_PRICE. Since S=1+p+g, the assumptions 24<=S<=30 and g<=11 give p=S-1-g>=12. For 0<=t<=g, X(1+t)<=X(1) implies

    Y(1+t) >= Y(1)-t X(1) = (p-t) X(1).

Together with P(1+t)<=p and p-t>0, this proves the note's direction:

    f(1+t) = Y(1+t)/(P(1+t)X(1)) >= 1-t/p.

Also G(1+t)>=g-t, while G and f are nonnegative beyond t=g. For Delta<delta, b-1=(delta-Delta)/A<=.006/4. Hence the omitted integral over [1,b] is at most g(b-1)<=11*.006/4=.0165, using G<=g, f<=1, and z>=1.

Let I_b be the integral of G f/z^2 over [b,S]. The preceding bounds give

    I_b >= integral_0^g (g-t)(1-t/p)/(1+t)^2 dt - .0165.

The two required integrals are exactly

    integral_0^g (g-t)/(1+t)^2 dt = g-log(1+g),
    H(g) := integral_0^g t(g-t)/(1+t)^2 dt
          = (g+2)log(1+g)-2g.

Moreover H(g)>=0 and H'(g)=log(1+g)-g/(1+g)>=0. Therefore the shifted coefficient is at most

    [1+log(1+g)+H(g)/p+.0165]/A
      <= [1+log(1+g)+H(g)/p+.0165]/4.

Using g<=11, p>=12, H increasing, and log 12<2.5 gives the exact rational upper bound

    [1+5/2+(13*(5/2)-22)/12+.0165]/4
      = 8783/8000 = 1.097875 < 1.10.

Thus SHIFT_PRICE.md:15-25 has the correct inequality directions and numerical cap. The assertion at verify_shift_price.py:16-17 checks the same exponential and rational bounds.

## 2. Error bounds and the r threshold - verified

Put a=4.05 and delta=.006. Independent exact-Fraction evaluation gives

    d = (1+1/a)(.135^2/48 + 5.5^2/(48*900))
      = 0.001346565643575674...,
    e = (1+1/a).185^2/48
      = 0.000889075360082304....

For Delta>=delta, the raised-price error is at most

    (30/16+.69)delta = .01539 < .0154.

For Delta<delta on [24,30], the error bound simplifies to

    (30/16)delta + 1.10(delta-Delta) + .69 Delta
      = (30/16+1.10)delta - .41 Delta.

Substituting Delta>=(1+1/a)r+d gives constant term
.017297908086133972...<.0173 and r coefficient
.41(1+1/a)=.511234567901...>.5. Consequently the bound is at most
.0173-.5r for r>=0. Taking the maximum of the Delta>=delta and Delta<delta case bounds is valid because the case is unknown.

Below 24, the analogous exact value is

    (24/16)delta + 3(delta-e) + .65e
      = .024910672903806583... < .025.

Finally,

    (1+1/a).0042 + min(d,e)
      = .006126112397119341... > delta,

so a lower box endpoint r>=.0042 forces Delta>delta in either band. Using the lower endpoint is conservative both for this threshold and for the error formula .0173-.5r. The assertions at verify_shift_price.py:30-38 and :47 match these calculations.

The implemented error expression `17300000-5*r//10` (and C++ `5*r/10`) subtracts a floored quantity, so it rounds the error bound upward, which is conservative. For r>=.0042, the C++ `max(.0154,.0173-.5r)` equals .0154; hence its branch is equivalent to the explicit Python threshold branch.

## 3. Tail debit and absence of double counting - verified

Use n for the cost count, reserving k' for the BRIDGE scalar. Let d_level=1+L, and split the exponent in Y_original(1)/Y_projected(1) into

    V_start = integral_1^d_level (1/P_0-1/P) dz,
    V_tail  = integral_d_level^S (1/P_0-1/P) dz.

FINITE_GAP gives V_tail>=J^2/(2 n p^2). The startup and tail intervals are disjoint, and J=G(d_level)=p k'-L is the same J as in BRIDGE section 5.

To check the factors independently, put B=Y_projected(1), R=Y_original(1)/B, and r=p/q-1. The inherited high-value comparison and B>=p exp(k') give

    Delta >= B[(1+1/q)R-(1+1/p)]
          = B(1+1/q)(R-1) + B r/p
          >= exp(k') [r+p(1+1/q)(V_start+V_tail)],

where exp(V_start+V_tail)>=1+V_start+V_tail was used on the entire exponent. Since p V_start is exactly the startup integral in BRIDGE (9), the additional tail debit is

    exp(k') (1+1/q) J^2/(2 n p).

Inside the isolated r bracket in (12), this is at least J^2/(1800p), because n<=900 and 1+1/q>=1. Replacing r by r+J^2/(1800p) therefore weakens the negative debit and is conservative for every price mu; no separate lower bound on mu is needed.

There is no double count. The r term comes from the difference of the prefactors, V_start comes from [1,d_level], and V_tail comes from [d_level,S]. The error estimate and the tail debit also use Delta in different terms. If the error satisfies E(Delta)<=E0 and Delta>=D, then

    E(Delta)-mu Delta <= E0-mu D.

Both bounds hold simultaneously for the same actual Delta. Even if the derivations of E0 and D share the finite-gap tail estimate, adding these two valid upper bounds does not count that tail twice in Delta and requires no independence assumption. SHIFT_PRICE.md:51-54 states this correctly.

The integer implementation has the required directions at verify_shift_price.py:59 and :74: p and k' are lower endpoints, L and P are upper endpoints, `md` and `dd` round down, J and J^2 are rounded down, and division by 1800 P uses the upper P. The subsequent product by the lower mu exp(k') also rounds down. Thus the certified tail debit is a lower bound.

## 4. Cap, root construction, and global margins - verified

The lower unrestricted odds g0/(1-g0) are correctly used for the 600-cost chord witness, while the upper Gamma value g=.801504 is used for the simple cap on K. The script obtains chord excess 4812777 trillionths and checks

    g/(1-g)+.006 < 1011/250.

This proves delta<=.006 by the witness monotonicity and K<=4.044 by the upper odds bound; the two directions are not interchanged. Independently,

    18(1011/250)^3 = 1190.435709312 < 1200.

I inspected every replaced `501` or `124` occurrence in verify_S.py and verify_projected.py. They are the cap numerator/denominator or its scaled comparisons. verify_cap4044.py:12-16 changes them to 1011 and 250 and adds exactly .003, .006, and .005 to the projected rows ending at 29, 30, and 32, producing errors .033, .016, and .005.

The root-reconstruction argument order at verify_cap4044.py:25-28 is correct for both signatures: S uses (U,t,p)=(record right endpoint,previous row level,row root), while PROJECTED uses (L,t,p)=(previous record right endpoint,row level,row root). Decreasing a trial root weakens the certified profit floor and makes the root inequality easier, so it is conservative. Failure after 100 decreases raises an error. Most importantly, line 37 reruns the complete verifier on the modified data, including every root and strict margin assertion; there is no silent acceptance from the construction loop.

For PROJECTED, the new cross-multiplied margin has the form

    (Q+epsilon_scaled-total)*1011 + 250 U > 0,

which is the correct positive-denominator form of
`total < Q+epsilon_scaled+(250/1011)U`, namely the cap 1+U/A0. The S54 scaled comparison was checked analogously.

The full cap replay passed with:

- S54: 17 intervals, 4360 mesh cells, least margin 35074299301 trillionths.
- PROJECTED: 150 intervals, 19928 mesh cells, least margin 118024515 trillionths, attained in the band ending at 32.

These exactly match SHIFT_PRICE.md:11.

## 5. Startup wrapper directions - verified

- The length and mass sources are rerun at cap 1011/250. The new STEP_LENGTH tuples (32,.195,.120), (36,.165,.105), and (29,.235,.140), and the strengthened floors at verify_shift_price.py:39-52, match the note and all passed.
- Disabling the beta<1 fast acceptances at lines 65 and 80 only removes possible acceptances; it cannot create an unsound pass.
- The raised-price calculation uses lower p, k', and lower-band S where the expression is increasing, upper P and upper-band S where required, upward `mu` for an upper denominator, and downward `md`/`dd` for the final lower price. The .69 cap and additional .04 base-price choice match WIDER_PRICE.
- The optional-row error increments in both startup sources exactly match verify_cap4044.py. The additional integral attempts for bands from 20 to 30 try the original optional row with its enlarged error in addition to the newly chosen base row; they do not remove the base test. From 30 onward the wrapper uses the projected rows alone, as stated in the inherited argument.
- Core source substitutions go through `edit`, which asserts a unique match. Temporary sources are compiled or executed with assertions enabled, and failures propagate through `subprocess.run(...,check=True)`.

## 6. Execution evidence and environment

Python 3.12 was not installed in this environment, so I used Python 3.11.15, which satisfies verify_cap4044.py's documented Python >=3.10 requirement. The default `python3` is 3.9.6 and stops at `zip(strict=True)` in the projected checker; that is an interpreter mismatch, not a certificate failure. The note already directs the reader to use Python 3.12.

Under Python 3.11.15 with `-B` and assertions enabled:

- `verify_cap4044.py` exited 0 with the margins in section 4.
- `verify_shift_price.py` exited 0, including chord excess 4812777 trillionths and all length/mass checks.
- `verify_shift_price.py --python` exited 0 and matched the C++ replay in every band.

The common box counts in increasing band order are

    9707 8091 35353 3763 4679 6787 15545 19613 25017,

 exactly as documented. The common cell counts are

    45040 72110 450450 34387 19678 28963 88068 130622 189271,

and the common depths are 26, 30, 34, 30, 24, 24, 27, 27, 29. The independent Python implementation reported maximum scaled sum 2238958613967.

## Objections

No blocking objection and no non-blocking mathematical objection within the requested scope.

Scope caveat, not a defect in these files: the 1/1800 tail simplification specifically uses cost count n<=900, and the activation claim inherits the upstream unrestricted and attaining-pair hypotheses. This review checked the new derivations and replayed the certificates; it did not re-prove those external lemmas.
