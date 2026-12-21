# Algebraic canonical test for a fixed normalized finite seller

**Status.** Exact univariate reduction for fixed rational seller data with zero minimum cost and positive masses, with a rational-enclosure prototype and exact examples. Supports nonaligned positive-profit profiles, bypasses and nonmonotone raw scores. This does not exclude a whole off-diagonal seller region or establish the eight-cost theorem. No issue or feature claim about arbitrary external software is made.

At a given odds $K>0$, let $n_K=N_K/\lambda$ for $\lambda=1/(1+K)$ and use the actual canonical test of [finite-support/THEOREM.md](../../finite-support/THEOREM.md) (B)–(D). The existing `unified-k/breaker/canonical_k.py` has an exact rational missed-cutoff routine, an interval approximation to the low prefix and a high tester normalized at type $1$. The present construction turns the moving-cutoff recursion into finitely many univariate rational pieces, treats the running maximum and arbitrary high value by root isolation, and recovers the full fixed-seller test.

## 1. Affine thresholds despite ties and bypasses

Use costs $0=c_0<\ldots<c_m$, masses $f_i>0$, $F_i=\sum_{j\le i}f_j$, and a type $v>c_i$ at which rank $i>0$ could be missed. Put $p_j(v)=F_j(v-c_j)$ and $M_i(v)=\max_{j\ge i}p_j(v)>0$. On a reserve-price cell $R\in[c_r,c_{r+1})$ with $r<i$, the largest profit available by missing $i$ without the reserve candidate is a maximum of some cost-bid lines $p_j(v)$; the lowest allowed price within that cell is the reserve $R$ and yields $F_r(v-R)$. The greatest permissible reserve for missing $i$ is therefore
$$
T_i(v)=v-\frac{M_i(v)}{F_r},\qquad
r=\max\{j<i:p_j(v)\ge M_i(v)\},
$$
with $T_i(v)=0$ if the set is empty. Indeed when such $r$ exists, $p_r(v)\ge M_i(v)$ puts the candidate cutoff at or above $c_r$. It is below $c_{r+1}$; if $r+1=i$ use $p_i(v)\le M_i(v)$ and strictly larger $F_i$, otherwise use $p_{r+1}(v)<M_i(v)$. At the tied reserve cutoff, the smaller acceptance wins. Higher reserves cannot miss the rank: either the current reserve cell bid has exceeded its cutoff, or every later lower price already had smaller profit at its price origin. This also shows why $\ge$ and not $>$ is needed. Any higher bid at or above $v$ has nonpositive profit and may be omitted.

Partition the buyer axis at all positive $c_j$ and pairwise intersections of the affine lines $p_i,p_j$. On each open segment each selected threshold is a fixed rational affine map of negative slope, or identically zero. Endpoints are evaluated at the true tie when needed. By THEOREM (B)–(C) the true raw scores are left continuous, upper semicontinuous and cannot jump upward from the right, and the true envelope is continuous. The same left continuity holds for the raw high test signal $\sum f_i(v-c_i)n_K(T_i(v))/v$ on $v>c_m$: use the atomless reserve measure below the seller top and the tie lemma as in THEOREM. The limit from above at $c_m$ may be included when taking the supremum over the open high interval, but no value at $c_m$ is counted as a high buyer constraint in isolation.

## 2. Exact finite representations and finite-algebraic optimum

At rational fixed seller data and rational $K$, the first cell of $n_K$ is exactly $(K-M/(f_0 v))_+$, with activation breakpoint $M/(f_0K)$. By induction across higher cost intervals, cut each affine-threshold segment at inverse images of all earlier envelope breakpoints. A lower threshold always satisfies $0\le T_i(v)<c_i$ when positive and $v>c_i$. Thus on each new segment,
$$
\psi_K(v)=K+\frac{-M+\sum_i f_i(v-c_i)n_K(T_i(v))}{E(v)}
$$
is rational in $v$ with algebraic coefficients, without any active-set ordering hypothesis. Its reduced denominator is nonzero on the open cell and at both finite endpoints, because the true envelope and all previously used pieces are bounded there with finite one-sided limits. A putative rational pole at an endpoint with finite limit is removable. The singularity at zero is already excluded by the base activation. Isolate the roots of the derivative numerator in each segment; a derivative that vanishes identically means a constant piece. The running maximum on a decreasing piece is the incoming record, while an increasing piece either retains that record, crosses it once and follows the piece, or follows it on the entire cell. Crossing a previous algebraic record requires solving one rational equation. Thus every envelope piece is a rational function of $v$ or a constant algebraic record, with a finite partition into algebraic endpoints. The argument uses exact ordering and comparisons in real algebraic fields, or first-order elimination over real closed fields. No sampling approximation is needed for existence of the representation.

On $v>c_m$ there is no need to scan forever: if $v>c_m/f_m$ then the full-trade bid $c_m$ gives surplus $v-c_m>(1-f_m)v$, strictly more than even the crude maximum profit of any partial bid. It is available at every reserve at which a partial bid could be feasible. Thus the high score is zero beyond $c_m/f_m$. Apply the same affine substitution and derivative-root scan to
$$
S_K(v)=\sum_{i>0}f_i(v-c_i)n_K(T_i(v))/v
$$
on the compact interval of high values including the two one-sided limiting values. The canonical pass conditions are $n_K(c_m)\le K+1$, $\sup_{v>c_m}S_K(v)\le1$. Everything is decidable over real algebraic numbers for fixed rational $K$. More generally, the graph of the envelope at fixed seller and varying $K$ is semialgebraic: on each cost interval use the graph of the already constructed preceding envelope, affine piece cases for the thresholds, and a bounded supremum formula with quantifiers over earlier values and the current type. Clearing denominators only when strictly positive and applying real quantifier elimination recursively gives a semialgebraic graph. Passing odds form a semialgebraic subset of $(0,\infty)$, and its finite endpoint is algebraic for rational seller data. This final assertion is an existence/effectivity statement, not a claim of low complexity nor an implemented parametric optimizer.

## 3. Rational-enclosure implementation

`verify_algebraic_canonical.py` is a practical prototype using SymPy polynomial real-root isolation over the rationals and standard-library Fraction interval arithmetic. No external install was needed; the cloud environment already had SymPy. It does not implement arithmetic in an algebraic number field. To keep every explicit breakpoint rational it isolates each critical root and record crossing into a rational interval. On monotone pieces it uses rational endpoint values. On a critical isolator, the lower record includes the attained rational endpoints once they are passed; an outward upper record comes from rational interval Horner centered in the isolator. On an increasing record-crossing interval it retains the lower record and caps the upper by the value at the right endpoint. Composition uses positivity of child weights to propagate both bounds. Each lower and upper envelope has its own breakpoints. Since the true envelope is continuous, pointwise bounds on open cells extend by their one-sided limits; the high scan includes all open-cell limits. A one-sided limit of the true score cannot exceed its supremum on the open interval, and the true score's left limit gives the adverse-tie value at each interior cutoff. The lower and upper enclosures may themselves be discontinuous; their one-sided limits still bound the corresponding true limits.

The mathematical finiteness/decidability conclusion above uses algebraic equality testing if required. The prototype yields exact rational inequalities when a positive margin is certified; cases with intervals straddling the target are **inconclusive**, not numerical counterexamples and not accepted as equality. It starts from closed rational enclosures, splits any interval in which a denominator enclosure accidentally contains zero, and uses SymPy's exact rational root isolation, asserting interval ordering and admissible endpoints. This is not a separate proof-kernel check of the root counts. Base and first-cell data, exact $\psi$ continuity facts, and adverse ties are essential. No machine float is used for certifying verdicts. A Bernstein shortcut works directly on exact rational polynomials to avoid avoidable large root-isolation calls.

## 4. Exact bypass witness against one-high verification at fixed seller

Take hazards $a=(1/8,1/8,1/8)$, positive-profit coordinates $Y=(3/4,4/5,3/4)$ at high normalization 1, and $K=29/5$. The middle profit exceeds the first. The unambiguous cost and mass coordinates are
$$
(c_0,c_1,c_2,c_3)=(0,11/32,31/80,1019/2048),\quad
(f_0,f_1,f_2,f_3)=(343/512,49/512,7/64,1/8).
$$
With $M=5631/40960$, exact scores are
$$
n_K(c_3)=7555604405869699/1301180308784720<34/5,
$$
$$
S_K(1)=6425081592497/6636159385600<1,
\qquad
S_K(6/5)=441927805317606931683577/437024977308098415820800>1.
$$
Root isolation gives the strict all-high enclosure $1.01176477<\sup S_K<1.01176479$. All three rational point scores were independently reproduced at zero interval width by the baseline `ExactCanonicalEnv` using its rational recurrence and direct high-cutoff calls. The example does not refute any welfare lower bound: it only demonstrates that for a **particular fixed seller** a passed low test and one passed normalized high type are not the full high test. Globally one may still scale each strict offending high instance separately to 1, moving its seller costs as well.

## 5. Exact all-high exclusion for three eight-cost bypass sellers

At the eight-cost milestone $K=204903/45097$, fix seven hazards all equal to $1/8$ and take the following $Y$ vectors in thousandths:
```
  (778,771,777,768,762,765,759)
  (850,840,820,855,840,842,841)
  (808,798,802,791,805,803,802)
```
Corresponding costs are $c_i=1-(7/8)^iY_i$ and masses are positive; all three profiles include strict high-profit bypasses already at $v=1$. The exact upper envelope yields $n_K(c_7)<421/100<K+1$ in all three. A faster high-only upper bound on each affine-cutoff interval $[L,H]$ is
$$
 \sup_{v\in(L,H)}S_K(v)
 \le \sum_i f_i\frac{H-c_i}H\;\widehat n_K(T_i(L+)),
$$
where $\widehat n_K$ is any certified upper envelope. Indeed $T_i$ decreases within its active affine segment and the true $n_K$ is nondecreasing, while $(v-c_i)/v$ increases on the high interval. This step never assumes the upper envelope itself is globally nondecreasing. Outward bounds from the side $L+$ are used even when the actual tie at $L$ differs; that true endpoint is covered from its left. The resulting leaf upper bounds are all strictly below $4/5$ for each seller, using 29 checked high subdivisions per profile. Thus these actual nonaligned eight-cost sellers pass both parts of the full test, rather than merely the high condition at 1. The certificates do not cover open boxes of arbitrary sale profiles.

## Replay

Run `python3 -B verify_algebraic_canonical.py` with SymPy available. It compares 1449 rational cutoff cases against direct adverse optimal bids, including exact adverse bids at the computed cutoff and values at profit-line ties, reproduces the bypass example, certifies a separate nonmonotone seller's full low and all-high passes, and separately checks the three eight-cost bypass examples. This is not a search or coverage thereof over seller data.
