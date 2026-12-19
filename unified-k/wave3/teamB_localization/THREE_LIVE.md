# Excluding exactly three live high ranks

Assume THREE_GAIN's attaining inactive setting. Exactly three
live ranks are impossible. Together with LIVE_BLOCK this leaves
at least four. This is conditional on the preceding lemmas.

## Stop the recursion at prefix edges

Use b=c_l, c=c₁, A=1−b, R=(b−μ)/A. Let W be the weight
of nodes entered through live ranks. Every such node has v≥c:
at its parent the bid at rank l beats or ties all higher bids
at high value one, hence dominates them at lower parent values
whenever a live gain is positive. At reserve c some prefix bid
therefore wins. The envelope increases strictly up to c, so no
maximizer below c is selected. Prefix children lie below b and
cannot have live children.

At such a node put g=Σ_{1≤i≤l} f_i(v−c_i)₊/F. Then
g≤(1−Q)(v−c), equivalently g≤(1−Q)(Qv+g−Qc).
Cancelling live edges gives Σ w(Qv+g)≤z over these nodes.
For the prefix scores use the weighted mean

    N₀=Σ_{1≤i≤l} f_i n(c_i)/(F−q).

At each node the factors (v−c_i)₊ decrease and n(c_i)
increases, so the outgoing prefix score is ≤g N₀ by reversed
covariance. Sum the frozen equations over live nodes alone:

    C+dW ≤ K G + N₀(1−Q)(z−QcW).                         (1)

For any prefix cost u, at a maximizing argument s≤u,
Qs n(u)≤K E(s)/F−d. Since E(s)/s is nondecreasing,

    Q n(u) ≤ K [E(u)/F−Qh]/u.

Use u=b for the first bound below, and E(u)/F≤u−(1−Q)c
followed by Jensen on 1/u for the second:

    Q N₀ ≤ K min(1−(Qh+μ)/b, 1−(Qh+(1−Q)c)(1−Q)/μ).

For any positive split m, use the first bound with μ replaced
by m when μ≥m, the second with denominator m otherwise.
Both branches apply to the same weighted mean.

## Joint bounds

Put p=1−exp(−t/3), a=3p, Δ=Aa−z≥0. In THREE_GAIN's
root-child calculation with preceding hazard sum P, the
normalized excess weighted by y is bounded by
[P(1−y)+J]/(R+P) for P>0. Thus

    G ≤ z + a/(R+a) [Δ + A a²/16].

Indeed P≤a, Σ a_i(1−y_i/A)≤Δ/A (here y_i is in F units),
and γαβ/(α+β)≤a²/16. The zero-prefix term is zero.
Also by INACTIVE_MASS's first-level bound weighted by z_i,
Σ z_i L_i≤z(1−μ+z/3−z/a) since Σz_i²≥z²/3.
Cauchy gives W≥z/(1−μ+z/3−z/a), increasing in z.
Use this lower bound on both sides of (1).

## Reproduction

    clang++ -O3 -std=c++17 -ffp-contract=off verify_three.cpp -o /tmp/bellamthree
    /tmp/bellamthree

PASS 3169515. The dyadic initial box contains p by
9/40<t<16/25 (use exp(x)≥1+x and exp(−x)≥1−x+x²/2−x³/6
at the respective endpoints), Q>9/20, b<27/100 and
0≤Δ≤3p. Use C=(1−p)^−3, d0=C−1−z. The first six passes
are SPARSE_FLOW's lower bounds for h,H,c and μ, with H
the total nonroot weight. D.h and the upper radial denominator
are used only for lower H. Each positive divisor is checked.
The code uses lower μ in both score ceilings, and mid is an
arbitrary split, so rounding its choice is harmless. The ratio
uses lower R and upper a. Z is lower z, strengthened by C/L.
Only strict separation in (1) rejects at the last test.

Interval primitives use binary64 with contraction disabled,
padding each basic operation by four unit roundoffs times
its magnitude plus 2^−1000 (also covering subnormal errors).
The signed product takes all four corners when necessary.
Bisection reuses the same midpoint on both sides. An unresolved
box at the width limit exits unsuccessfully.

A second local replay replacing lo and hi by nextafter(x,−∞)
and nextafter(x,+∞) respectively gave the same node count.
This checks rounding sensitivity, not the analytical reductions.
