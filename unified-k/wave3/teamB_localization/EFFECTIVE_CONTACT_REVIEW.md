# Review of EFFECTIVE_CONTACT.md

## Verdict

Under SHORT_STARTUP and the cited CONTACT, BRIDGE, LEVEL, and RATE inputs, I find no blocking algebraic, kernel-orientation, slope, oscillation, or strict-cell-sign error in the four requested areas. This verdict uses the natural reading that `CONTACT (3)` is imported with its common reserve pad at the seller top `T`, as explained below. If the phrase “prefix through one” was instead intended to put the pad at `1`, there is a blocking interface gap.

I replayed

    python3 -B verify_contact_constants.py

successfully. Its output was

    tail 1168694155/622067712
    PASS

This checks the scalar certificates, not the analytic inputs.

## Findings

### 1. Finite buyer tail: sound

For `r(s)=w(s)/(1-s)`, differentiation under the integral gives

    r'(s) = ∫_{v>s}(v-1) dM_buyer(v) / (1-s)^2 ≤ 0,

because all buyer values are at most the normalized high value `1`. Thus the top-deletion estimate really does bound the ratio at `h` by `(1+K)q`.

The second bound also has the correct direction. Put `r=w(h)/(1-h)`. Since the high atom contributes `1-h` to `w(h)`, low values at most `1` imply `1+B≥r`. Dividing the aggregate-gains inequality by `q` therefore gives `r≤(1-M)/q`. Combining this with

    1-M ≤ qh+q(1-h)(1+log(1/q))

yields `r≤1+(1-h)log(1/q)`, as claimed. The displayed integral bound follows from the suffix-contact inequality at `h` and `F=q` below `h`.

The rational grid uses outward endpoints in the correct directions. In particular, whenever the bisection sets `hi=m`, the inequality `q*exp_lower(m)>1` implies `q*exp(m)>1`, so `hi` remains an upper bound for `log(1/q)`; the fact that `lo` need not be a true lower enclosure does not affect the result because only `hi` is used.

For later use, the high atom must be removed from the total tail. The proof does this correctly in effect:

    ∫_{low}(v-s)_+ dM_buyer(v) = w(s)-(1-s) ≤ 0.9(1-s).

### 2. BRIDGE kernel orientation and hole estimate: sound

The orientation in §2 is correct. BRIDGE (1) gives

    Y(u)/Y(a) ≤ barY(u)/barY(a),

hence

    K(a,u)=1-barY(u)/barY(a)
          ≤ 1-Y(u)/Y(a)
          = (v-s)/(1-s)

in unit-high physical coordinates, with `u=E(v)` and `s=r(a)`. Since `Z_a` integrates only over low buyers, §1 yields `Z_a≤0.9`, not merely `1.9`.

The two density cases give the stated uniform hole bound:

- If `D` is nonincreasing, reflection gives `∫(z-a)D≤∫(d-z)D`, and `Z_a≤0.9` leaves a factor at least `0.1`.
- Otherwise `∫(z-a)D≤2∫(d-z)D`, and `Z_a<0.45` leaves a factor greater than `0.1`.

With `D≥1/54²` and `∫_a^d(d-z)dz=(d-a)²/2`, both cases give at least `(d-a)²/(20·54²)`. The exponential estimate for `G(a)/(a+p)≥0.45` has the correct algebra, and the verifier's grid endpoints are outward. Its two additional assertions also cover `r≤0.01` and `r≥10` using only the square term. The `δ`, level-to-physical length, and final `10^-20` constants are consistent with SHORT_STARTUP and RATE.

### 3. Slope lower bound and oscillation: sound

Write `N` for the numerator before the derivative correction. Substituting the raw equation and applying the stated nonpositive covariance gives

    N ≥ λ M_X X/E_X.

The derivative correction is at most `480e·E_X`: earlier slopes are at most `80`, every `β_i≤6e`, and `Σu_i(v-z_i)≤E_X`. Consequently

    P' ≥ λ M_X X/E_X²-480e
       ≥ λ M_X q-480e
       ≥ 1/576-480e > 1/1000,

using `E_X≤1`, `X≥q`, and the stated uniform lower bounds. Once positivity on the current segment is known, `P(t_i)≤P(v)` gives `N≤X`, hence `P'≤X/E_X≤80`. The induction therefore is not circular: earlier monotonicity proves current positivity, and current positivity then proves the current upper bound.

The oscillation estimate also accounts for the entering atoms and moving cutoffs. On one cell,

    ΔN ≤ (80+6+6)e+480e².

Here `80e` is the motion of `P`, the two `6e` terms bound the CDF/cell-mass changes, and `480e²` bounds motion of earlier cutoffs. Since `E_X≥1/80`, `ΔE_X≤e`, and the quotient is at most `80` (conservatively `81`), the quotient variation is bounded as displayed. Adding the derivative-correction range `[0,480e]` gives less than `20000e`, matching verifier line 36.

### 4. Strict cell signs: sound

The integral estimate has the right sign. Nonnegativity of `(1+Y)P` and `D_{k,P}` gives `J_{k,P}≥-wP'`; `D_{k,P}≥0` follows from `P≤1` and `γ_k-P≥-λ_k`. Thus the transported-mass integral is at least

    -1.9d(p+20000e)A_*.

The high-correction bound is the finite-slope version of CONTACT §4: `1-c_i≥d-e`, the two prefix increments supply `p(A_*+S_*)`, and the subtracted increment costs at most `80eA_*`.

For the low correction, both arguments of `T` remain in the cell. Its absolute derivative is at most

    (v-x)_+ [80β_i + (20000e+80β_i)]
    = (v-x)_+ [160β_i+20000e]
    ≤ 21000e(v-l)_+.

Integration over low buyers uses the high-subtracted tail bound `0.9d`, giving the claimed `-21000e·0.9dA_*`.

Finally, using `0≤A_*≤S_*`, `d≥1/6`, and `p≤80`, the total is indeed at least

    dS_*[0.1p-(3·80·6+1.9·20000+0.9·21000)e].

The `3·80·6` term exactly covers the `2ep/d` and `80e/d` conversions. Since `p≥1/1000`, verifier line 38 proves strict positivity. For a singleton, `A_*=S_*=0`, so there is no unestimated error term. The conclusion concerns suffix contact only and properly does not assert equality of consecutive contact profits.

## Objections and required clarifications

1. **Conditional objection: make the reserve pad explicit.** CONTACT §2's exact comparison (3) uses `dP` below a common `R0` and moves the remaining pad to `R0`; in the present unit-high finite setting the natural choice is `R0=T`. Then `X-F` vanishes at `T`, low types at most `T` retain the required sign, and moving high reserves to `T` only improves high welfare. If the pad were instead placed at `1`, CONTACT's derivation would retain an additional signed high-posting term `(1-P(1))U(1)`, and the present proof does not bound that term. Add one sentence stating that (3) is used with the common pad at `T`. Under that reading, this is only a clarification, not a counterexample.

2. **Activation consequences should be cited or derived.** Section 1 uses `h<c_1`, `F(h)=q`, and the suffix high contact at `h`; §3 also uses `q≥1/6`. These follow in the canonical cutoff framework from rank-one activation (`h<θ_1(1)≤c_1`) together with RATE's `T≤1-λ` and `K≤91/20`, but they are not stated in SHORT_STARTUP itself. Naming that derivation would make the tail and slope constants independently checkable. I do not see a mathematical failure once these standard consequences are supplied.

No other objection found in the requested scope.
