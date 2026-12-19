# Comparing the first drop with its hazard row

Assume FULL_ORDER and a first drop at j. Use FIRST_GLOBAL's
A,r,u,R,H,a,C,δ and ORDER_ROWS notation. Here P=Σ_{i<j}a_i,
D=r+P, b=a_j, y=Y_j/x=1−h, V=D+h, U=V+by.
By TOP_FLOOR and FULL_ORDER, .03(1+r)<P<.17(1+r),
0<h≤ε=.15. In particular P<1. Set f=1−P≤Q=P_{j−1}.
The ordered root tree maximizes the high sum at these parameters.
By TOP_FLOOR and ORDER_ROWS we must have

    Σ_{i<j} a_i J_i=0,    J_j≤0.

## Lower bound on b

Use PREFIX_INTEGRAL through rank j−1 with the actual mean.
Write d=δ/K, and use in place of d

    d₀=[d−[D(P−u)−R(1−P+u)]₊ P/(1−P+u)]₊.

This is the covariance loss of HYBRID_BOX §6. Flooring at zero
is valid for slope lower bounds by FULL_ORDER. In the deficit
bound it only decreases d. Thus TOP_FLOOR (2), divided by K,
still holds with d₀ and with D log(D/r)/P−1 added on the left
by the excluded root rectangles in HYBRID (Early).

For clarity, the final adjacent comparison changes as follows.
At a common parent v≥c_j let L=(v−c_{j−1})/(1−c_{j−1})
and l=(v−c_j)/(xP_j). Then L≥l as y≤1. The second slope
multiplier in ADJACENT_MARGIN is now l. The j cutoff is in
[c_{j−1},c_j] where the right slope at the preceding cost
is still an upper bound by concavity. Lost parents are exactly
children of incoming rank j with weight wb l/(U−b l), since
their cutoff is c_j−xQ b l and hence its denominator is
U−b l.
This is at most wb l/D. At the root l=y≤1, so in the lower
bound one may replace l by one, retaining the entire original
positive first-cell contribution. At low common parents drop
the nonnegative slope coefficient as before. For all comparisons
the weighted low multipliers sum to at most a−rH≤A−rH,
by flow and (v−c_i)/(xP_i)≤(v−s)/x. For the unpaired b term
their sum is exactly e of ORDER_ROWS. Consequently

    d₀(F+add) ≤ 2(1+A−rH)[P−r log(D/r)]+(1+e)b P/D,       (1)

where F=P²/(rD²)+2[log(D/r)−P/D] and add is the nonnegative
first-cell improvement of PREFIX_INTEGRAL. Indeed the weighted
adjacent sum telescopes to P J_j≤0.

Given any lower b₀, put T=A−P−b₀, U₀=D+b₀. Then

    e≤m=min(A−rH, T−U₀ log(1+T/(U₀+ε))).

Use ORDER_ROWS flow e=t−UW, U≥U₀, t≤T and
W≥log(1+t/(U+ε)). The displayed difference increases with
T and decreases with U₀ (differentiate or integrate
1−U₀/(U₀+ε+z)). Apply (1) three times from b₀=0. One
may stop immediately if b₀>A−P or b₀≥1. In the loop the
code uses positive-part T, so impossible values remain excluded.

## Upper tests for the hazard

Set N=(1−d/V)₊, p=(1−fN)/V, and

    w=[H−u/r−log(1+(P−u)/R)−b₀ y/V]₊,
    nmax=1+(P²/2+Ph−d)/V.

Then ORDER_ROWS (2) implies

    C(1+H)/(K(1−b₀)) + hN ≤ yp + (1+A−P)p m.             (2)

Indeed the omitted score term is nonnegative since e≤yW.
ORDER_ROWS (1) further implies

    [C(1+H)/(1−b₀)−yH]/K
      ≤ y nmax + yw − fN(yw−m)₊ + (A−P)p m.               (3)

The root score n_j/K is at most nmax by LAST-SPLIT §2
on the prefix with hypothetical next coordinate h. The
nonroot bracket divided by K is at most y−QαN+b p l:
use n_i≤n_j≤n(v), nonnegative lower slopes and α≤1.
Sum α to get yW−e. Since W≤w by root rectangles and
z−fN(z−m)₊ is increasing, (3) follows. The coarse tests
use y≤1, V≥D and the upper nmax at h=ε (increasing since
PD≥P²/2). The refined tests bisect h adaptively.
For the left side use C/K=d+(1+r+a)/K and group terms
before replacing K by κ, since (1+r+a)(1+H)/(1−b₀)−yH>0.

## Sharpenings on small boxes

Let G denote FIRST_GLOBAL's gain, g an upper bound. Use
g−dH≥C/K and thus (g−dH)/(1+r)≥1/(qK), both to bound
the early test and to improve the first-hazard lower d.
For the gain corrections at b use HYBRID_BOX §6 (paragraph
following the covariance test). These survive arbitrary ordered
profits since FIRST_GLOBAL's gain proof bounds the j-th
summand by the hazard times 1 plus the preceding pair sum
divided by r plus preceding hazard sum. This retains both
the unused rectangle on the b cell and the later subtraction
of b²/2 from the pair numerator. Lower 1/q using the exact
two hazard factors and the exponential of the remaining sum.

The code variable gap starts at .15 and may decrease. Write
g* for the actual final decline and d⁺ for an upper bound
on d. Apply FULL_ORDER (1) at P instead of the last prefix:
decreasing that prefix to P weakens the left side of the tail
test because H+n̄≥n₀. If B≤(H+C/A)/K is positive then

    1−D B−(1−P)(1−d⁺/D)
      ≥ g* [ B + d⁺(1+r)/(D(D+g*)) ].

This is obtained by using n₀/K≥1−d⁺/(D+g*) and expanding.
The coefficient 1−P−g* is nonnegative by the initial ranges.
Alternate upper bounds for g* four times, then use
a≥P+(1−gap)(A−P). The analogous test at the first drop
uses its actual h. All gap-dependent tests below allow any
valid upper bound gap.

The prefix root weight lower bound is u/r+log(D/R).
For the subsequent root rectangles use denominator D+gap
plus the intervening normalized gain. The first .85 b₀
(or (1−gap)b₀) of width lies in the j rectangle. One
may skip the rest through position b₀ before integrating
the remaining widths from there. This justifies the test
with denominator D+b₀+gap even if the j rectangle ends
before b₀.

Subtract from w the prefix children of nonroot parents,
of total weight at least

    u(a/R−H)₊ + (P−u)(a/D−H)₊.

Indeed TOP_FLOOR's multiplier estimate applies separately at
each prefix rank i, and the child denominator is at most r+p_i.
For j itself these nonroot children weigh at least b e/U since
their denominator is U−b l. Lower e by (t_low−U w)₊ before
subtracting. These are disjoint incoming ranks. Use both
t=a−P−by and (1−gap)(A−P−b)≤t≤A−P−b.
With W≥log(1+t/(U+gap−h)), improve m using the same formula
as before with remaining decline gap−h. In (2) restore the
positive term fN(yW−e) on the left, taking a lower bound
on W and an upper bound on e. In (3) one can also use

    yW−fN(yW−e)+bpe
       = (fN+bp)t + [y(1−fN)−U(fN+bp)] W.

Use both endpoints of the W interval because the coefficient
can change sign.

Finally in (1) replace (1+e)b by (y+e)b and add on the left

    d₀ P [h+b(yW−e)]/D².

The root slope saving is at least h times the preceding
scaled slope: its two savings in ADJACENT_MARGIN sum to
h[(1−a_{j−1})p_old+a_{j−1}K/D]≥h p_old by (14).
For low common parents L−l=h+bα≥bα. Sum their retained
terms using Σ wα=yW−e. No improvement to the internal
negative terms is required.

## Subdivision protocol

Use FIRST_GLOBAL through the chord, then the same bounds as
FULL_ORDER §1 and GAP_CONTACT for d. The scalar
tests in this note use outward interval operations as in
HYBRID_BOX. The inverse log arguments have the same lower
r guard as FIRST_GLOBAL. The additional cover function bisects
a closed interval at a shared midpoint. If any interval remains
unresolved at its tolerance, the enclosing test fails and the
outer four-dimensional subdivision continues. Neither the
width nor the count guard certifies any box.

Compile clang++ -std=c++17 -O3 -ffp-contract=off verify_order_split.cpp
-o /tmp/order_split. Run with each integer 0 through 29 as the
only argument. Slice j covers A in [1/8+j/16,1/8+(j+1)/16].
Require exit zero and a PASS line for each slice separately.

The Python driver replay_order_split.py compiles into a temporary
directory, checks the exit status and slice index of each process,
and labels runs restricted by --slices as PARTIAL. Use --jobs to
control concurrency. The local run of verify_order_split.cpp
(SHA-256 5daec4c2c32393c0db3d2399890d1a8c16e43da876c700965400c49cf697c335)
produced PASS on every slice. Outer nodes in increasing slice order:

    7907509 1251009 430345 171243 146047 127445 160919 227829
    406123 761797 814355 100159 8353 3069 1457 1179
    1031 769 471 437 315 289 251 249 121 107 103 99 91 91

The total is 12523262, counting internal outer nodes but not
subdivisions of P,h,b. The original parallel shell driver did
not propagate every process exit status. All 30 individual logs
were checked for their unique PASS line, which is emitted only
after rec returns normally. The Python driver also checks
individual process return codes. Its separate batches covering
0–7, 8–10 and 11–29 also passed, including 1982275 outer
nodes in the middle batch. The result excludes a strict
first drop subject to the stated dependencies and interval
protocol. Independent review of this step remains outstanding.

Run Python 3.12 -B verify_order_margin.py for an independent
rational check against the actual adjoint differences before
imposing stationarity. It also verifies suffix flow and the
children subtractions. Among the seeded active examples 1195
have zero covariance loss and 204 have positive loss. These
finite regressions are separate from interval coverage.
