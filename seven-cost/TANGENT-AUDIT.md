# Independent source audit: six-dimensional Bregman gate and matched radial tails

**Scope and decision.** I found no defect in the mathematical bounds, directed enclosures or partition for the sources below. This is an independent source audit with exact, finite arithmetic cross-checks and a complete small-slab replay. It is **not** a second complete replay of the six-hazard cube or the lower switch slab. At the time of this audit the producer's six-hazard search had **not** yet reported an exhaustive PASS. Progress counts alone cannot certify the unrestricted theorem.

The gate to be discharged is (X) in [SHARP §4](SHARP.md), not a new minimizer enclosure. A clean six-dimensional PASS from the reviewed source, plus successful switch slabs 12 and 13 and the previously checked [inner gate](INNER-TANGENT.md), covers that partition. No other seven-dimensional hazard runs are needed on this route. The equations audited are those of [log_bregman.md](log_bregman.md) and [INNER-TANGENT §§1–3](INNER-TANGENT.md).

## Source identity and replay scope

Expected SHA-256 with one final LF after trimming all terminal LFs:

- six_bregman_affine_candidate.cpp: 6ad25008211d65d90832b58c58f8e668c0ff50a3ccfe1062af7eae924dcf2691
- verify_outer_affine_switch.cpp: 48feffc944e99270f4bb6c416d003869c02707a4bf90fa7666e2ff30f16de34d

My untrimmed copies, matching the notes with an extra final LF, have hashes 772c5ce7da85093235ecef96c3171dd673cc25d240ab3b17a3c3b7f0231fc3e6 and 43c4a674243331bbab662adc19ffbc2199ebf7642fd7df42ec8ba77ff132cc10, respectively. The first matches the six-hazard producer's recorded working source. The second has one multibyte comment; use UTF-8.

Exact arithmetic check:

~~~sh
python3 -B audit_tangents.py
~~~

The script compiles both expression evaluators under undefined-behavior sanitization, compares their enclosures against separate rational forward automatic differentiation in six **independent** normalized prices, and reruns the unchanged upper radial slab. It uses 36 dyadic centers with point, corner and interior probes at each center. It checks the value, six unconstrained partials, radial gradient, five multipliers and six normalized prices for each evaluator, plus the curvature denominator, six residual coefficients and five projected multipliers on the six-dimensional path. The random seed only selects cross-checks, never proves a sign. Results here:

~~~text
PASS six_bregman_affine_candidate.cpp 108 exact rational probes
PASS verify_outer_affine_switch.cpp 108 exact rational probes
enclosures 5400
OUTER PASS cell=13 calls=1919 depth=14 mu=960 act=0 LP=0 sq=0 shift=0 inner=0 mass=0
~~~

These 5,400 inequalities check implementation agreement on probes. They are **not** a proof over untested boxes. The material evidence for the exact global gate must be the complete recursive replay and supporting analytic inequalities; decimal precision of the family minimum is a distinct question.

## 1. Geometry and the common evaluator

For fixed hazards define $W_i=a_iY_i$, $V=1+\sum W_i$, $Z_i=1-Y_i+\sum_{j\le i}W_j$, $D_i=Z_i-W_i$, $z_i=Z_i/V$, $q=\prod_i(1-a_i)$ and $k=462573/100000$. For six ordered positive levels below one, both $D_i$ and $Z_i$ are strictly positive. In the notation of the logarithmic lemma,
$$
 r_{i+1}=(1+\sum_{j\le i}W_j)/V,\qquad
 x_i=a_i(r_{i+1}/z_i-1)=W_i/Z_i\in[0,1).
$$
The identity $r_1=q+\sum_i a_iP_{i-1}z_i=1/V$ follows by substitution into the backwards recurrence. Hence $\ell_0=(r_1/q-1)/k$ has positive coefficients and $\ell_i=(1-a_i)\ell_{i-1}+a_i z_i$. The normalized deficit is
$$
 \mathcal R =1/k-\sum a_i+\ell_6+\sum_i \ell_{i-1}(a_i/z_i+f(x_i)),\qquad f(x)=x^2/(1-x).
$$
This equals $(1-F)/(kqV)$ for the unrelaxed forced score, not the true clipped score. The direction $J_K\le F$ needs activity and $K\le k$, independently verified in the assembly.

At the diagonal trial $Y_i=Y$, the C++ arrays named ell store **$V\ell_i$**, not $\ell_i$. Their initial value $d/k$ uses $d=\sum_i a_i(1/P_i-Y)=1/q-V$. Thus the value expression is the displayed normalized deficit, including the final division by $V$.

To differentiate, treat $z$ as independent coordinates first. Put $A_i=\partial \mathcal R/\partial\ell_i$ and $C_i=\partial \mathcal R/\partial r_i$ for reverse propagation in the recurrences. At the diagonal the reverse equations give
$$
 A_6=1,\qquad A_{i-1}=(1-a_i)A_i+a_i/z_i+f(x_i),\qquad
 C_1=A_0/(kq),\qquad C_{i+1}=(1-a_i)C_i+\ell_{i-1}a_i f'(x_i)/z_i .
$$
Consequently
$$
 g_i=\frac{\partial\mathcal R}{\partial z_i}
 =a_i\left(A_i+C_i-\frac{\ell_{i-1}}{z_i^2}(1+r_{i+1}f'(x_i))\right).
$$
Using $f'=(1-x)^{-2}-1$, $b_i=1+\sum_{j>i}a_j$, $p_i=\sum_{j\le i}a_j$ and $P_i=\prod_{j\le i}(1-a_j)$, one obtains the source's factored equations:
$$
 A_{i-1}-1=(1-a_i)(A_i-1)+W_i\left(1/D_i+(b_i-1)/Z_i\right),
$$
$$
 C_i=m_i+A_0P_{i-1}/(kq),\qquad
 m_1=0,\quad m_{i+1}=(1-a_i)m_i+
 (V\ell_{i-1})a_i W_i(D_i+Z_i)/(Z_iD_i^2),
$$
$$
 \ell_{i-1}(1+r_{i+1} f'(x_i))/z_i^2
 =V\ell_{i-1}\left((b_i-1)Y/Z_i^2+(1+p_iY)/D_i^2\right).
$$
These are bot, top and the last summand of g in each Eval. Substituting the diagonal before taking derivatives would not yield the required unconstrained gradient; the implementations do not make that mistake. The radial coefficient is $H=\sum b_i g_i$. The stated cancellation-free $\mu_j(g)$ follows by collecting the coefficient of each ordered tangent slack, described next.

## 2. Lower support in log coordinates

The reference result supplies an extension of $\mathcal R-\sum_i\beta_i z_i$ convex in $\log z$, with
$$
 \beta_i=a_i\left[\frac{13q/P_i-1}{12}
                 +\frac{(13-1/q)P_{i-1}}{12k}\right]>0.
$$
I checked the ingredients: $q\ge1-\sum a_i\ge1/4$, so the coefficients are positive; the cross term uses the log convexity of $f(a(e^u-1))+a/12$ on $u\ge0$. The bound $a\le1/4$ reduces the positive-numerator case to $4-31x+52x^2+35x^3\ge0$, proved by its quadratic lower tangent with second derivative at least 104 on $[0,1]$. At zero the derivative is zero, so extending constantly below zero is valid. The log-sum-exp domain $u_i<\log(1+1/a_i)$ is convex and contains both endpoint profiles. No assumption that the physical ordered domain is log convex is needed for this extension.

For $y_i=z_i^*\log(z_i/z_i^*)$, let $\delta r_7=0$, $\delta r_i=(1-a_i)\delta r_{i+1}+a_i y_i$. Each ordered constraint $(1+a_j)z_j\ge z_{j-1}+a_j r_{j+1}$ is tight at a diagonal trial. The tangent of the log of its right side gives
$$
 T_j=(1+a_j)y_j-y_{j-1}-a_j\delta r_{j+1}\ge0\qquad (2\le j\le6).
$$
Writing $u_i=y_i-\delta r_{i+1}$ gives $T_j=u_j-u_{j-1}$ and $y_i=u_i+\sum_{j>i}a_j u_j$. For any vector $w$,
$$
 w\cdot y=H(w)y_1/b_1+\sum_{j=2}^6\mu_j(w)T_j,
\quad H(w)=\sum_i b_i w_i,\quad
 \mu_j(w)=\sum_{i\ge j}\left(w_i+a_i\sum_{\ell<i}w_\ell\right)
             -\frac{H(w)}{b_1}\sum_{i\ge j}a_i.
$$
The two functions use the same factored formula, with no $w_1$ dependence in any $\mu_j$. The supporting bound, valid for each physical profile, is
$$
 \mathcal R(z)\ \ge\ \mathcal R(z^*)+g\cdot y+
 \sum_i\beta_i z_i^*\left(e^{y_i/z_i^*}-1-y_i/z_i^*\right).             \tag{1}
$$

## 3. Six-hazard gate: radial payment and negative multipliers

In six_bregman_affine_candidate.cpp, lines 133–184, the routine forms
$$
 Q=\sum_i\beta_i b_i^2/z_i^*,\qquad
 k_i=H(g)\beta_i b_i/(Qz_i^*).
$$
This vector $k_i$ is distinct from the scalar $k$. Its radial component is exactly $H(g)$, by algebra rather than by outward-rounded equality. Applying the previous identity to $g-k$ removes its radial term. Status of the order coefficients:

* The enclosure of $\mu_j(g-k)$ is computed once using the ordinary interval for $H/Q$ and once using affine subtraction with shared coordinates. Taking the larger **lower** endpoint is sound, including when the affine variant throws and is skipped.
* The source fixes $m_1=m_7=0$ and a nonnegative point constant $m_j$ no smaller than $\max(0,-\mu_j(g-k))$ for the entire box. As $T_j\ge0$, one may replace $g\cdot y$ by $k\cdot y-\sum m_j T_j=-\sum_i w_i y_i$, where
$$
 w_i=-k_i+(1+a_i)m_i-m_{i+1}-a_i\sum_{j<i}m_j a_j\prod_{j<h<i}(1-a_h).
$$
The accumulator adj is the last sum before multiplication by $a_i$. Retaining the **same** constants in the negative neighbor terms is critical; the source does so.
* For $c_i=-w_i/\beta_i<1$ the infimum of the separate linear-plus-curvature expression in (1) is $-\beta_i z_i^* [c_i+(1-c_i)\log(1-c_i)]$. Since the bracket has second derivative $1/(1-c)$ and zero value and slope at zero, its upper bound is $c_i^2/[2(1-\max(c_i,0))]$. The source takes the lower endpoint of $w_i/\beta_i$ to check the corresponding positive denominator. Negative $c_i$ do not need a lower cutoff.
* If every $m_i=0$ the scalar bound sums instead to a loss at most $H(g)^2/[2Q(1-\max_i\max(k_i/\beta_i,0))]$. The code checks the latter maximum conservatively against $15/16$ and uses an upper enclosure of the loss. The branch with penalties uses the analogous coordinate guard. A rejected guard is not an acceptance.

Any trial in the selected interval $[\lfloor 2^{40}/40\rfloor\,2^{-40},3/8]$ is admissible: each trial is a genuine diagonal, not necessarily stationary or active. Approximate bisection signs and reuse of a parent switch only select it; no step assumes that bisection isolates a root. A successful dyadic penalty test therefore covers **all** ordered physical switches and profit ratios at the tested hazards, without needing to match $z_1$. A depth failure or exhausted resolution cannot return PASS on an unproved interval.

## 4. Seven-dimensional radial-tail terms

In verify_outer_affine_switch.cpp, lines 160–221, the comparison is matched, $z_1=z_1^*$. Write $B_j=\sum_{h\ge j}a_h$ and $\Delta_j=(Y_{j-1}-Y_j)/V$. The linear physical constraints give
$$
 z_i-z_i^*=\sum_{j=2}^6 C_{ij}\Delta_j,\qquad
 C_{ij}=\begin{cases}
 B_j(b_1-b_i)/b_1,&i<j,\\
 b_i(1-B_j/b_1),&i\ge j .
 \end{cases}
$$
This is the same linear inversion as for the tangent with the first coordinate set to zero. All $C_{ij}\ge0$. Thus $y_i\ge0$, and $0\le T_i\le(1+a_i)y_i\le(1+a_i)(z_i-z_i^*)$. This latter inequality is used **only** for matched trials. With $s^*$ the matched switch and $V^*=1+A(1-s^*)$, activation gives
$$
 k s^*+V^*\ge1/q,\quad
 s\ge\sigma=\max\{1/37,(z_1/q-a_1)/(kz_1+1-a_1)\}.
$$
Since $V=[a_1+(1-a_1)s]/z_1$, direct elimination gives
$$
 \sum_{j>1} B_j\Delta_j
 =\frac{b_1(s^*-s)}{V^*[a_1+(1-a_1)s]}
 \le\frac{b_1(s^*-\sigma)}{a_1+(1-a_1)\sigma}.
$$
Omission of $V^*>1$ is conservative. The code uses a lower bound for $\sigma$, so its computed nonnegative budget hgpos further enlarges the range.

1. If $\mu_j\ge0$ throughout the box, then $\mathcal R\ge\mathcal R^*$. At exterior boundaries the weak diagonal sign follows by continuity from the strictly exterior positive domain. This is valid even on a face shared with contact, not by assuming sign inside the entire contact box.
2. The spread test multiplies the budget by the largest cost per unit budget, $\max_i\sum_j (1+a_j)(-\mu_j)_+ C_{ji}/B_i$. The cases $i>j$ and $i\le j$ in the source equal $(b_1-b_j)/b_1$ and $b_j(1/B_i-1/b_1)$, respectively. The rowwise version bounds each individual $z_j-z_j^*$ by both $1-z_j^*$ and its budget times the largest row coefficient.
3. For $y_j\ge0$, the nonnegative quadratic part of (1) is at least $\beta_j y_j^2/(2z_j^*)$. Completing the square pays at most $z_j^*[(1+a_j)(-\mu_j)_+]^2/(2\beta_j)$. The rowwise minimum of this cost and the linear row cost is valid: each controls the same row **including** its nonnegative curvature. It does not spend any curvature twice.
4. A shifted trial uses an independent diagonal switch $c/256$ from the displayed finite list. The code reevaluates its whole gradient and requires all five order multipliers nonnegative. It pays the radial term in (1) using $1-1/u\le\log u\le u-1$ at $u=z_1/z_{1,\mathrm{trial}}>0$, with signed interval multiplication. No matched-coordinate dominance is assumed for the shifted trial.

## 5. Directed arithmetic and coverage

In both sources $B=2^{40}$, stored signed endpoints are bounded by $2^{59}$. A basic interval product uses the minimum and maximum of the four exact signed 128-bit products, or the monotone two-endpoint formula for nonnegative operands; the shifts give floor and ceiling, including negative products in C++20. A reciprocal rejects a nonpositive lower endpoint. Sums or differences of two stored integers fit within $2^{60}$ before narrowing. The largest norm sum is eight nonnegative magnitudes at most $2^{59}$, bounded by $2^{62}$; products and sums of at most three such stored-magnitude products fit in signed 128 bits. No hidden wraparound is needed.

For the affine state $c+\sum_i d_i\xi_i+[-e,e]$, $|\xi_i|\le1$, the same input symbols must be used everywhere for a given hazard. They are: the six-dimensional trial is a point; the seven-dimensional trial has a seventh symbol. A midpoint rounded toward the lower endpoint with radius to the upper endpoint may cover one extra grid unit, never less than the original box. A product keeps the constant and first-order symbols, charging $|c_a|e_b+|c_b|e_a+\operatorname{rad}(a)\operatorname{rad}(b)$ plus one rounding unit for the constant and each coefficient. The sources use seven and eight units, respectively. The reciprocal checks $c>r=\operatorname{rad}(a)$ and uses
$$
 (c+h)^{-1}=c^{-1}-h c^{-2}+h^2/[c^2(c+h)] .
$$
It encloses the coefficient $c^{-2}$ by squaring an outward interval for $1/c$, explicitly accounts for its interval width and the existing independent remainder, then covers the nonnegative final error $[0,r^2/(c^2(c-r))]$ by an outward midpoint shift. Every reciprocal exception rejects the route or demands further subdivision. No floating-point diagnostic affects acceptance.

The six-hazard initial cube is $[\lfloor B/125\rfloor/B,1/4]^6$. A mass shortcut applies only to boxes disjoint from the required open sum interval $(3/8,3/4)$. The only deferral requires **all** hazards inside the contact box $\mathcal A/256$. All remaining undecided boxes split into closed children whose union is the parent. The seventh placeholder is assigned a dyadic point before every gate comparison. A complete PASS leaves all exterior hazards covered and only a subset of the closed contact hazards to check.

In the seven-dimensional selector (lines 250 onward), each earlier coordinate is set to its contact interval before the first low or high coordinate selected. Running selectors 12 and 13 therefore checks exactly $\mathcal A/256$ times $[\lfloor B/37\rfloor/B,19/256]$ and $[28/256,9/32]$. Interior deferrals require the whole matched box; both contact faces are included by the inner theorem. The union with $\mathcal C/256$ is the complete matched range. For an all-7D fallback, the first-exit selector geometry for 0–11 is also exhaustive **if all selected sources use this same geometry and every required selector completes**; I do not count unreviewed variants as covered. Selector 14 is the contact box, not an extra exterior proof.

## 6. Required completion evidence

~~~sh
set -eo pipefail
g++ -std=c++20 -O3 -march=native -Wall -Wextra six_bregman_affine_candidate.cpp -o six_bregman
./six_bregman
g++ -std=c++20 -O3 -march=native verify_outer_affine_switch.cpp -o outer_switch
./outer_switch 12
./outer_switch 13
~~~

The reported radial counts are 2,205,689 calls, depth 24, and 1,919 calls, depth 14. I personally reproduced the second, not the first. For the six-dimensional run record the complete PASS counters and exit code from the reviewed source, or audit any changed source separately. Leave (X) open until the completion evidence is obtained. Exact source audit, producer completion, independent replay and numerical precision are different facts.

## 7. Optional all-seven-dimensional fallback: additional source review

I compared the following incremental variants against the audited radial-tail source and each other. Hashes use the same single-terminal-LF rule. I did **not** repeat the expensive fallback searches. Individual producer runs and whole-selector coverage must be tracked in [OUTER-AFFINE](OUTER-AFFINE.md); this source review does not certify missing selectors.

| Suffix of verify_outer_affine_*.cpp | Normalized SHA-256 |
|---|---|
| v3 | aab66ad810aca650dd8172d2ef48d0fa1fe98ef880d308f26573e1fe240450a0 |
| v10 | cb919fa39e38e0b07f827085e4a88ec986040f2557e8254a59f43c8939c77ffa |
| v11 | dab9c44e2ed376037015ac7f18a66f93fa43d19dd45d1ea31be92d65c8a5f5c4 |
| v14 | 5f3dc21f01d557d77b2341aaa936456463da3ed9e36d2cfdc18de61bfaa95ea9 |
| v21 | 5501db6481ad512d04a785a7da55edf8fc61aff2596400c811972483af1a09ea |
| bands | b0cdfa261990c92128d60b111f397696b3f7d49eb2ad54b72047769aa8f63ebf |
| slice | 1aacbf73320b749fe61dea77a7d1584ba725e62e15c588f8500df7d5d230f407 |
| v20 | bc858b044818116d5739d6e96c42a97054d5599e1779c6e5fa54dcbee6fb5cc3 |

* v3 retains $V^*$ in the budget denominator (the sharper expression in §4) and uses the same logarithmic lower and upper inequalities with correlated affine hazard arithmetic. Multiplying by a signed radial derivative is safe since the log is enclosed on both sides.
* v10 applies the same one-sided logic at $2^{-36}$ grid and $2^{58}$ stored magnitude cap; the signed product and square shifts were all adjusted. The AM–GM activity guard uses $q\le(1-A/6)^6$ and the necessary matched activity $q(1+A(1-s^*)+ks^*)\ge1$. Heuristic sensitivity bisection changes traversal, not accepted regions.
* v11 adds a signed endpoint test. At a diagonal trial, $d z_i^*/d s^*=b_i/(V^*)^2$, so $d\mathcal R^*/d s^*=H/(V^*)^2$. If the interval for $H$ has one sign, the appropriate endpoint supplies a lower bound for the entire interval at the same hazards. The replacement interval retains the original upper endpoint and the remaining multipliers and activation data are **not** evaluated merely at the endpoint.
* slice keeps the spread budget affine on a box only if a single lower-switch formula dominates throughout. It requires nonnegative budget before certifying all five linear alternatives. The lower-corner activity rejection is valid since $1/q-1-A(1-s^*)-ks^*$ increases in each hazard and decreases in the switch ($A<k$). The shifted trial boxes translate the same switch interval without changing its noise coordinate; scaled shifts use the same original coordinate times a rational factor. For $x=z_1/z_{1,\mathrm{trial}}-1>-1$, the bound $x-x^2/[2\min(1,1+x)^2]\le\log(1+x)\le x$ follows by Taylor's theorem. The four switch subintervals use the same integer rounding at adjacent boundaries, so their union covers the parent exactly.
* v20 adds a combined spread and curvature bound. For any fixed $\theta\in[0,1]$, a fraction $\theta$ of each negative linear order term is covered by $\theta$ times the LP bound, and the remainder by $(1-\theta)^2$ times the quadratic square-completion bound using the entire Bregman curvature. The interval midpoint here merely chooses a valid, clamped dyadic $\theta$; no optimality of that choice is required. A nonpositive lower denominator in its selection throws and cannot certify an unproved sign. This variant need not be used for a slab already obtained by an earlier accepted source.

* v14 coincides with slice except that the optional switch quarter selection and scaled radial-shift test are absent. The argument for those retained checks is identical. v21 differs from v20 only in the recursion depths at which accepted tests are attempted; the arithmetic and selector geometry coincide.

* bands differs from slice only by a five-way rather than four-way partition of the switch; selectors 0–4 use shared internal boundaries at $17,22,29,39$ over 256. The extreme selectors retain the original lower and upper domain endpoints.

In all these variants, the first-exit selector geometry of the six hazard coordinates and the switch remains unchanged. No defect identified in the above deltas.

## 8. Modular six-dimensional alternative and mixed coverage

The normalized SHA-256 of **six_bregman_modular_extended_candidate.cpp** is `adfecc2729113b68f11ca1e83ceb6dade71b19cdbd4cc9c0fdbde28045286559`. The source differs from six_bregman_affine_candidate.cpp only in the resource guard (200 million instead of 90 million calls) and the optional selector in main. Neither changes the arithmetic or the acceptance conditions. **Do not use the failed original full-cube run as a certificate.** That unsliced run reached its guard at 90,000,002 calls and exited with status 1.

For a decimal integer argument $c\in\{0,\ldots,11\}$, the modular source starts from the entire enclosing hazard cube, restricts each coordinate strictly before $j=1+\lfloor c/2\rfloor$ to its closed contact interval, and takes the entire low (even $c$) or high (odd $c$) tail of coordinate $j$. The remaining hazards retain the enclosing domain. No switches are excluded by this six-dimensional gate: trial switches merely choose supporting planes whose deficiencies are paid by the audited logarithmic bounds. Thus it is valid to replace an individual seven-dimensional selector in §7 by the same numbered six-dimensional modular selector, provided the latter has an exhaustive PASS. Since all relevant contact endpoints are exact multiples of $1/256$, the differing dyadic grids of the outer hazard enclosures cannot leave a gap at a contact boundary.

Selector 3 is $a_1\in[10,22]/256$, $a_2\in[26/256,1/4]$ with all remaining hazards unrestricted in the enclosing cube. Its producer reported PASS with 18,888,583 calls, depth 36 and no contact deferrals. Selector 0 is the full low-$a_1$ tail $[\lfloor B/125\rfloor/B,10/256]$ with $B=2^{40}$. Producer completion must be specified separately from this source audit for each selector actually used.

## 9. Low-first-hazard split variant

**verify_first_hazard_slices.cpp** has normalized SHA-256 `8df15b84346e32bb75ab84ee1ccd41e1aa1a145fee438c5ec33e74e63c6b4724` (one extra LF gives the producer execution hash `978893b41e013bdb1be84b740e77691f56fc8263148c34091f55c4b57590810d`). Relative to v21, two additional trial functions choose dyadic reference switches either by offsets from the matched-switch midpoint or a short midpoint-gradient bisection and offsets. Both re-enclose all hazards of the original box; the scalar midpoint evaluations select trials only. They require all corrected order multipliers nonnegative at the trial and then the same signed radial logarithm enclosure as the audited earlier shifted tests. In detail, for $w=z_1^{\rm match}/z_1^{\rm trial}-1$ with lower interval endpoint $\underline w>-1$, one encloses $\log(1+w)$ by subtracting the entire interval $[0,\max w^2/(2\min(1,1+\underline w)^2)]$ from $w$, and only then multiplying by the possibly signed coefficient $H z_1^{\rm trial}/b_1$. The integer offset factors are all at most five in absolute value and cause no overflow at $B=2^{36}$. Exceptions skip the trial, never certify a sign.

For selector 0 the additional arguments 0 and 1 cover the entire low first-hazard slab, using exactly $[\lfloor B/125\rfloor/B,1/32]$ and $[1/32,10/256]$. The third optional diagnostic selector 2 is not a substitute for that union. Upper part 1 was reported complete at 37,106,559 calls, depth 35. As with the earlier selectors, source audit and complete execution are separate requirements.

An optional refinement uses **verify_first_hazard_octants.cpp**, normalized SHA-256 `4912bf062baac0291b8f637eda5ff871523aaa386107f55b17be482b60d997b5`. Its added necessaryCap discard proves only a **true** score exclusion: $S=V-1\le V^*-1$ and $(k+1)q(V^*-1)\le1$ contradict (D) of SHARP. This does not require the forced sign in the discarded region. The guard is higher, at 250 million calls. Arguments $0,0,j$ for $j=0,\ldots,7$ split the lower first-hazard part on adjoining integer grid boundaries $l+\lfloor(h-l)j/8\rfloor$, $l=\lfloor B/125\rfloor$, $h=B/32$. No sign operator other than the cap changed; all eight lower subruns plus the upper part are needed if this route is chosen.

A modular recovery variant **six_bregman_modular_recovery_candidate.cpp**, normalized SHA-256 f0fda8e40c8fbb3e794ad3dd78383113233bba18629898461bd010c532762321, differs from the modular 6D checker only by per-box alternate trials from depth 58 onward, progress/diagnostic output and an optional subdivision. The offsets $\pm2,\pm4,\pm6,\pm8$ divided by 512 are added to the trial; only trials strictly between 0 and 1 are tried, and each reruns the entire earlier gate on the same six hazard intervals. Exceptions are not accepted as certificates. The unmodified one-argument call 0 covers the entire low first-hazard slab. The optional calls $0,j$, $0\le j\le7$, cover only the lower part and use the same integer partition rule as the 7D octants, but with **different grid scales** ($2^{40}$ instead of $2^{36}$). Thus do not freely mix octants across implementations: any such hybrid must first compare actual endpoints at the common finer scale. The ends of the lower interval are rounded outward at $1/125$ and exactly $1/32$, so either complete octant set is compatible with the full upper run. This is a source audit, not a report of a passing execution.
