# Two separated exposing values or one above the next cost

Take any attaining adverse pair with k≥3 costs and a finite worst
buyer as in EXPOSURE. Fix 1≤j<m and put c=cⱼ, d=c_{j+1},
F=Fⱼ, B=F_{j−1}, a=1−B/F, and

    V = min_{l>j} (F_l c_l−F c)/(F_l−F).

Then either there is a supported v in (d,V], or the supported
values in (c,d] have minimum w and maximum u satisfying

    w−c ≤ a (u−c).                                           (1)

In particular a single exposing value in (c,d] with no exposure
above d is impossible.

**Proof.** Assume no support in (d,V]. By EXPOSURE there is at
least one value in (c,d]. Suppose w−c>a(u−c). Raise c to
c'=c+η<w and increase F to F'=F(u−c)/(u−c'), keeping every
other cost and cumulative fixed. For sufficiently small η>0 this
leaves both adjacent masses positive. Write ε=F'−F=Fη/(u−c').
The mean drops by Bη+ε(d−u)>0 and rank-j bid profit changes
by exactly ε(v−u). Every supported v>d has a strictly better
higher cost bid than rank j, and this persists for small η by
finiteness.

Compare loss (missed positive gains) and first best at each
supported buyer and every reserve R≥0.

* For v≤c all positive gains and positive-profit decisions are
  unchanged. First best falls by the mean drop.
* For w≤v≤u the gain of rank j changes by

      (F'−B)(v−c')−(F−B)(v−c)=Bη+ε(v−u).

  This is positive for all sufficiently small η since at w the
  ratio to η tends to F[(w−c)/(u−c)−a]>0. First best falls
  weakly by ε(d−v). For R<c, only the best profit covering j
  can change and it weakly decreases, so under adverse ties a
  formerly missed rank j stays missed. If it was already missed,
  the best lower action is unchanged. If it was covered there
  was zero loss. For c≤R<v the old loss was zero as well.
  For R≥v both opt out, so the increase in gains raises loss.
* For v>d a rank-j bid is strictly dominated by a higher bid,
  even at the cheapest price of its interval, in both sellers.
  Thus if R<c, lower and higher alternatives are unchanged and
  either both affected ranks trade or neither trades. The latter
  case increases loss by the mean drop because first best is
  unchanged. If c≤R<d the old bid covers both ranks, and a new
  lower bid (possibly on [c,c')) cannot improve welfare over that
  old bid. More explicitly the same bids ≥d are available and
  have unchanged profit and acceptance. A new lower bid can only
  miss extra gains. For R≥d the trade sets are unchanged and
  shutdown loss, if applicable, increases by the mean drop.

Consequently expected loss at every reserve weakly increases.
Some supported buyer has v≤c, since otherwise c lies strictly
below the least buyer and the collapse in continuous/SUPPORT §3
contradicts strict decrease as in EXPOSURE. Hence expected first
best strictly decreases. Since minimum loss is positive, this
contradicts attainment.

## Terminal implication

For the canonical one-high buyer with k≥8, assume full high
activation. Then the **last three positive ranks have equal
high bid profits**. Indeed TERMINAL_GLOBAL gives Y_{m−1}=Y_m,
so all low values are ≤θ_m(1)=c_{m−1}. If j=m−2 is bypassed,
EXPOSURE shows the only branch that can contain values above
cⱼ is the rank m branch. Its selected child is at most c_{m−1}
and every descendant is ≤cⱼ because only costs ≤cⱼ can have
positive gain there. Thus there is just one value in (cⱼ,c_{m−1}]
and no exposure higher (the high type bypasses j). This contradicts
(1). The strict drop alternative is excluded by TERMINAL_TWO.

For any k≥4 the same argument rules out this bypass whenever
Y_{m−1}=Y_m, even without full activation. No unconditional
claim for the case Y_{m−1}>Y_m is made.

Run python3 -B verify_strong_exposure.py for a rational regression
on the pointwise comparison, including both sellers' reserve
breakpoints and interiors. Observed PASS 29948. The test filters
for the finite-motion inequalities rather than assuming that any
single fixed step size works for every possible buyer.
