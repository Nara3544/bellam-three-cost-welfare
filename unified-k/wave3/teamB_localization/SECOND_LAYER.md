# A second-level score bound

Use WINDOW and COUPLED_PRICE notation in an inactive attaining tree,
with J=z/y, C=(S+K)y, A=1−b=py and D=E(1)/F=Sy. Write B≥1+K.
The following bound has no rank-count restriction.

Let W₁ be the actual first-level mass. Write N for the weighted
score on the second level alone. At a first-level occurrence v the
frozen equation is

    L_v n_v = K(L_v−y) + Σ g_j(v) n_child,
    L_v=E(v)/F, g_j(v)=(f_j/F)(v−c_j)₊.

Discarded children contribute zero. Sum with first-level weights
z_i/L_v. Since Σ z_i n_v=C, the second-level sum of weight times
denominator times score is

    T = C−Kz+KyW₁,    T/D ≥ d = [1−κ(J_hi−W−1)₊/S_lo]₊,

where W≤W₁ is the first-level HARMONIC floor and κ≥K.
For each rank j let T_j be its part of T. For live ranks put
Y_j=F_j(1−c_j)/F, and for inactive positive ranks put Y_j=A.
In either case every such child's denominator is ≤D−Y_j.
Indeed E(1)−E(c_j)≥F_j(1−c_j) for live ranks, while for
inactive ranks E(c_j)/F≤b−μ=D−A−z. All Y_j≤A by LIVE_BLOCK.

Let M be the previous lower bound on total nonroot mass H.
For v>h and c_j>h, (v−c_j)₊/(1−c_j)≤(v−h)/(1−h).
Every retained nonroot has positive score, hence v>h by
INACTIVE_TRANSFER. We may therefore sum w(v−h) over all
nonroots to bound the first level. By flow cancellation Σ_nonroot wv≤z/Q=hJ. Consequently
T_j≤Bρz_j for live ranks with ρ=h(J−M)/(1−h).
All child scores here are bounded by B as in INACTIVE_MASS.
Thus, using t≥log C,

    Σ T_j(1/Y_j−1/A) ≤ Bρ Σ_live (a_j−z_j/A)
                        ≤ Bρ(t−J/p) = e.

If d>0, rescale all T_j down proportionally to total dD.
The rescaled sum of T_j/Y_j is at most b₀=e+dS/p.
Cauchy gives N≥Σ T_j/(D−Y_j)≥d+d²/(b₀−d)
for the rescaled terms. Indeed the mean Y_j/D with weights
T_j/(dD) is at least d/b₀ by the harmonic mean inequality,
then apply Jensen to 1/(1−x). In particular b₀>d.
Use zero when d=0. The code uses rounded-down d throughout
the rescaling and upper endpoints for e and S/p.

With F₀ the HARMONIC first-level score floor and R≤C/Q,
the full nonroot sum in INACTIVE_TRANSFER (2), with 1/q=C/Q, gives (B−R)H≥R+F₀+N. Take the maximum
of this floor and the earlier GEOMETRIC_WEIGHT floor. Adding
the prefix correction to N could double count second-level nodes.

## Application

Run python3 -B verify_second.py and repeat with --python.
For 242≤k≤258 use WINDOW with n=258, chord m=241,
δ≤.015, κ=4.053, and optional errors .049, .055, .041,
.032, .023 then zero. PROJECTED minimum margin is
473095845 trillionths. Use .134 for the common startup
floor below 30 (the band ending at 29 retains .140).
The omitted shift allowances .044 and .040 dominate
11δ/4 and 10δ/4. Below 24 use .068 below 20 and
.0418 above 20, reduced to .0411 at r_lo≥.0122.
The other parameters follow WINDOW, including UPPER406.
C++ box counts in band order are

    5241 8339 212553 198975 47759 16317 13415 16571 20105

The Python replay matches all nine triples of box count, cell
count and depth. Totals are 539275 boxes and 13874873 cells.
The chord excess at m=241 is at least 17903906 trillionths.
