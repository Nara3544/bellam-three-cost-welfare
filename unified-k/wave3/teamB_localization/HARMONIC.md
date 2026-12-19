# Joint harmonic bound for live root children

Use INACTIVE_MASS notation. Let n be the live count,
a an upper bound on Σ a_i and L an upper bound on K+1.
For weights 0≤w_i≤z_i, Z=Σw_i>0, set

    d=1−μ+z−Z,   J=n[(1+Z/d)^(1/n)−1].

Then J<a and

    Σ w_i/L_{v_i} ≥ aJ/(a−J).                          (1)

Indeed L_{v_i}+y_i≤1−μ+p_i≤d+Σ_{j<i}w_j because
all unused z_j−w_j are nonnegative. Thus the product of
1+w_i/(L_{v_i}+y_i) is at least 1+Z/d by telescoping,
so Σ w_i/(L_{v_i}+y_i)≥J by arithmetic-geometric means.
For any u≥0,

    1/L_{v_i}+u²/y_i ≥ (1+u)²/(L_{v_i}+y_i).

Since Σw_i/y_i≤Σa_i≤a, the desired sum is bounded below
by J+2Ju−(a−J)u² for all u. Finiteness forces J<a.
Taking u=J/(a−J) proves (1). One may always use the
smaller J=log(1+Z/d) without a live-count restriction.

* With w_i=z_i this bounds the first-level weight, hence W.
* With w_i=s_i/L it bounds the first-level weighted score
  below by LaJ/(a−J), using Z=C/L. This replaces C/D*
  when stronger in the radial bound of GEOMETRIC_WEIGHT.

The two tests are simultaneous lower bounds on different
quantities. No parent or child is counted twice within a test.
For interval arithmetic J increases with Z and decreases with
d. The expression aJ/(a−J) decreases with a and increases
with J. Insert an upper a in both positions and a lower J
in both positions, rejecting when the denominator is nonpositive.

## Charging unused gain

Let A=1−b, b=c_l. LIVE_BLOCK gives y_i≤A for every live rank.
For the score application, replace a in (1) by

    a' = a−(z−C/L)/A.

Indeed Σ w_i/y_i=Σ a_i−Σ(z_i−w_i)/y_i≤a'.
For the five-live checker the gap variable is Aa−z, so
a'=(gap+C/L)/A. The mass application retains a. For an
arbitrary number of live ranks one may split the available
range of z into slices and take the upper endpoint for d
and the lower endpoint for the debit in a'. In particular
this debit must not be evaluated at the upper endpoint.

## A cubic correction for the finite rectangle error

Use PREFIX_FLOW with M=B+s and A=1−b. In original gain units
the function g=√(−f′) is (A+M)/(M(A+x)) below M and 1/x
above. It is continuous, with −g′≥ρg² for ρ=M/(A+M).
On a rectangle [l,r], set u(x)=∫_l^x g and U=u(r).
For l≤x≤y≤r, integration of −(log g)′ gives

    g(x)/g(y) ≥ exp(ρ(u(y)−u(x))) ≥ 1+ρ(u(y)−u(x)).

The left sum excess is ∫_{l≤x≤y≤r} g(x)² dx dy.
Changing variables to u(x),u(y) makes the integrand g(x)/g(y),
so the excess is at least U²/2+ρU³/6. Jensen over n rectangles
therefore adds ρ length³/(6n²) to PREFIX_FLOW, where length
is its lower bound for ∫g. All deeper charges are unchanged.

## Reproduction

Compile verify_five_harmonic.cpp with the flags on its first
line. Under LEAF_COVARIANCE's eight-cost, five-live assumptions
the interval [32646/32768,1] returned PASS 376045. Thus
Q<32646/32768. A trial starting at 255/256 was unresolved.
The checker uses the first four positive terms of twice atanh
for the logarithm in J and terms through degree four of exp
after dividing by five. It also substitutes the upper a' for
a in the Cauchy estimate Σs_i y_i≥C²/(La') of INACTIVE_MASS.
The cubic term uses 6n²=150.
Replacing both rounding helpers by outward nextafter also returned PASS 376045.

## Arbitrary live count

Combining PREFIX_RESIDUAL with the closed band [.597,.598]
gives Q>.598. Run python3 -B verify_harmonic.py (PASS 22519,
PASS harmonic 9413). It uses the count-free log form of (1)
in both applications, with a upper bounded by T, the upper
endpoint of log C. For the radial test the atanh argument is
C/[2L(1−μ+z)−C], using lower C, lower μ and upper z.
For the mass test it is z/[2(1−μ)+z], using lower z and μ.
Both truncate twice atanh after degree five, with the first
result rounded down to a multiple of 10⁻⁷. No unused gain
debit or cubic correction is required for this band.
A wider run ending at .600 reached the subdivision guard.
