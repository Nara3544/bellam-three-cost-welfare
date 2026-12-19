# Effective full activation from 112001 costs

Under the dependencies of EFFECTIVE_STARTUP, full high activation
holds whenever k≥8 and δ=K−A≤0.00012. This includes k≥112001.
The result concerns the attaining canonical one-high setting.
It does not assert the absence of later holes or strict drops.

## 1. Length from the first-level score

Use the unscaled notation of EFFECTIVE_STARTUP §1. Write
t=log C, κ=501/124, B=1+κ, and W for all nonroot weight.
Since Γ<0.801504, the new δ still gives K<κ. By S54,
Qh=C/(S+K)>C/59. Also KQh=C−1−z+μ and z≤t(1−h),
so Qh≥(C−1−t)/(κ−t). Use t in [9/40,11/10] as in
INACTIVE_BYPASS and INACTIVE_GAP. INACTIVE_MASS (2),
with Q increased to one, gives

    D=1+z−C/(2B)−C/(Bt)>0,    W≥(C+C/D)/(B−C).

QUADRATIC and W≥0 imply, for x=(c−h)/h,

    x/(1+x)² ≥ h C(1+W)/[κ(z−QhW)] > 16500/284089.

For the strict numerical step verify_startup_length.py takes
a degree-eleven exponential lower sum at the lower t endpoint,
uses the two preceding lower bounds on Qh (also valid for h),
upper t times one minus lower h for z, then upper D and lower W.
All operations are exact fractions. Nonpositive upper denominators
reject by the prior inequalities. The right constant equals
0.066/(1.066)², so the startup length L≥x exceeds 0.066.

## 2. A base price even if projected activation is later

Follow EFFECTIVE_STARTUP §§1–3 except that Δ≥δ is no longer
assumed. The case Δ≥δ gives the same bound as there.
For Δ<δ the projected activation level at the global odds
is b=1+(δ−Δ)/A>1. Compare the artificial density D starting
at 1 with the global canonical posting density divided by Γ
starting at b. By POSTING §1 the latter on [b,S] is

    1/z − bar_x(z)/z² ∫_b^z 1/bar_x(s) ds ≥ D(z).

The projected high's loss is bounded by global feasibility.
On [1,b] use D(z)≤1 and G(z)≤G(1), so

    J_bar ≤ (S+K−Δ)/A + (δ−Δ)G(1)/A.

The density only matters until the projected seller top,
since G is zero thereafter. BRIDGE (10) gives
G(1)=pk'≤√(2p·4.05)<18.67 for p≤43. Thus, with μ_b<1,

    J_bar + μ_b Δ ≤ 1+S/K + (54/16+4.92)δ.

Indeed S(1/A−1/K)≤54δ/16 and
(δ−Δ)(1+G(1))/A + μ_b Δ ≤ 4.92δ. Hence
(54/16+4.92)δ < 0.001. All projected dual rows apply directly at K.
The integer checks of STARTUP with L≥0.066 and error increased
by 0.001 exclude all nine bands, as in EFFECTIVE_STARTUP §5.

## 3. Rounding only the positive continuous part

Use the original FAMILY optimum with high H in (2.119,2.121),
switch w>0.134 and seller CDF F. Its zero mass p exceeds 0.56.
Keep the atom at zero and round the continuous part upward on
n=112000 equal intervals in [w,1], of width h<0.866/n.
The maximizing buyer for the loss is kept unchanged and has
only values v≤1 and v=H. Write D_v=E max(C,v). We bound the
change in realized welfare minus Γ times the change in first
best at each reserve and buyer by 0.59hD_v.

First, on any whole grid cell the expected rounding increase
is at most h/2 times its mass, since density is increasing and
distance to the upper endpoint decreases. The zero mass stays
fixed. Outside newly trading draws, welfare can rise by at most
the rounding increment, and first best rises by that increment
if C≥v. Thus an upper bound on the compensated change there is

    (h/2)[(1−Γ)(1−p) + Γ(F(min(1,v+h))−p)].

This uses all cells meeting C<v for the second term, and all
cells for the first. For v≤1 convexity of F on [0,1] gives
F(min(1,v+h))−p≤(1−p)(v+h).

For R<w there are no new trades because the original posting
profit is still attained at R and all alternative profits only
decrease. For w≤R<1 and v>R, let s be the next grid point
at or above R. By EFFECTIVE_STARTUP §4 newly trading draws
are contained in (R,s]. Their contribution is bounded by

    (v−R)(F(s)−F(R)) = (v−R)(H−1)(s−R)/[(H−R)(H−s)].

This is at most h at v=H. For v≤1 the function
(v−R)/(H−R)² decreases since 2v<H, giving at most
h v (H−1)/[H²(1−h/(H−1))] < 0.251 h v.
All other reserves have no new trades.

At v=H the sum is at most 1.22h<0.59hH. At v≤1 use
D_v≥v and D_v≥E C≥1/(2H)+1/(6H²)+1/(12H³)>0.28
by integrating the first three geometric terms in
(1−s)/(H−s) on [0,1]. The coefficient relative to hD_v is
at most 0.251+0.22·0.801504+0.22(0.2+h)/0.28<0.59.
Integrate over the buyer. The new benchmark is at least
the old, so γ_{n+1}≤Γ+0.59h. Converting to odds as before
gives δ<0.00012, also for every larger support budget.

## Reproduction

Run python3 -B verify_short_startup.py and separately
python3 -B verify_short_startup.py --python. Both use the
45-box length check. Both integral implementations gave counts
17321, 15065, 59703, 6753, 5985, 9935, 20875, 25429, 31785
in band order. The wrapper makes only the same three changes
as EFFECTIVE_STARTUP with 66000000 and 1000000 fixed-point
units for the length floor and added error respectively.
These computations check the numerical inequalities only.
