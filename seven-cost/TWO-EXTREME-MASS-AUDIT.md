# Independent audit: simultaneous very-low and high hazard exclusion

**Verdict.** The two-extreme mass lemma correctly excludes **true canonical strict violations** on ordered seven-cost profiles where one hazard is at most $1/64$ and a different one is at least $15/64$. I reproduced 12,270 leaves, 24,539 calls and depth 18, exit 0, using a fresh standard-library Python run. It does not prove the unrelaxed forced deficit nonnegative on this wedge.

## Product gate

Let $z=1/64$, $Z=15/64$, and $\mathcal A$ denote the actual hazard sum in a given scalar box with endpoint $A_-$. The derivative of the logarithm of the AM–GM upper product in the high coordinate $v$ has sign $(\mathcal A-u)-5v$. This is negative throughout the allowed replacement interval $Z\le v\le v_{\rm actual}$, since $\mathcal A-u\le3/4<5 Z$. The replacement is feasible for the AM–GM relaxation because $\mathcal A-u>Z$ and all relaxed entries stay below one. At fixed $v=Z$ the derivative in the small coordinate $u$ has sign $\mathcal A-Z-5u$. Hence replacing $u$ by its upper endpoint $z$ is valid **only** when $A_-\ge Z+5z$. Otherwise the independent one-large AM–GM bound is valid. Both upper-product formulas decrease with the total hazard sum.

The grid-scaled rational numerator and denominator in the two branches implement exactly those quantities: for fixed $z,Z$ use $q_{\rm up}=(D-z)(D-Z)(4D-a+Z+z)^4/[D^2(4D)^4]$, and for only fixed $Z$ use $(D-Z)(5D-a+Z)^5/[D(5D)^5]$. Thus $\mathrm{LQ}/D$ is a lower reciprocal. Using the left endpoint for $d$ is justified: along either pointwise majorant $Q$, $(1/Q)'$ equals $(1/Q)/(1-(A-\text{fixed sum})/\text{remaining count})\ge1$. Therefore $1/Q-1-A(1-t)$ is nondecreasing in $A$ and in $t$. Truncation below by zero is safe since actual $d$ is a nonnegative normalized seller mean.

## Variance gate

Activation and ordering give $r_*\le t_i$ for all six cells. The small/large gain bounds in the note follow, including the latter's monotonicity in its hazard since $1-r_*>0$. These are distinct indices since $z<Z$, so the two squared departure terms are additive, without needing an assumption about the other four weights. In code the lower $S$ divided down by six and upper $S$ divided up by six enter opposite terms. The affine lower bound for high gain uses upper $At$ and lower $(A-Z)r_*$; $A_->Z$ makes its direction valid. Squaring clipped nonnegative lower gaps preserves direction; upper denominator $2S$ and final flooring ensure subtracting only a lower variance correction. The result is a sound upper bound on the Jensen abscissa $m$ used in MASS.

## Rounding check and resolution

Everything after the new $m$ calculation is inherited from MASS. The bisection starts at one and only raises it using the exact rearranged sixth-power comparison with lower $S$ and upper $t$. The activation cutoff is strict. The slope weights are nonnegative and rounded in the conservative direction; in the intermediate case the exact dyadic mixing coefficient rounds down from its largest allowed value, with $F_0<F_1$. The resulting fixed-point score-bound multiplication by an **upper** $C$ merits an explicit sign proviso when an intercept upper bound is negative. Two equivalent ways to close this in the final artifact are:

1. Assert, at each score-accepting leaf, that its implemented upper $F_1$ or upper mixture is nonnegative. This is true at all 32 direct-score and 12,154 mixed-score leaves; the other 84 leaves use only the cap or activation. The independent instrumented replay counted zero negative accepted intercepts.
2. Use $\mathrm{mh}(C,\max(0,F_1))$ and $\mathrm{mh}(C,\max(0,\mathrm{mix}))$ in the respective acceptance comparisons, replacing a negative upper intercept by zero. The standalone cleaned variant gives identical leaf counts and maximum depth. The same changes in baseline MASS also retain all four replay outputs: 559/290/590/4,054 leaves with depths 20/18/17/15. Its original accepted score leaves also never have negative upper intercepts.

Normalized SHA-256 (one trailing LF) for the original new checker is 1e3b44c77a4635ad106e71b35d572ca6fb88fa20eae32b45b80ca2bbe7fd1a77; the cleaned equivalent is 9681674042ccd7f0d1ca42f3ece429ee48b8a8b3daeab8966f91045a098c9bf0. The author's final checker adds the two clamps with an explanatory comment; its normalized SHA-256 is 30751a418473e5e06515d4cc64ae8560e3538d51557fa41dcc1df0962250f4eb. I independently replayed that exact source with identical counts as well. These are independent script variants, not changes to any running outer producer.

## How it can be composed

The lemma is invariant under the choice of extreme indices, but for selector 0 a convenient closed partition is:

* $a_1\ge1/64$, with all other original bounds, handled by outer replay;
* $a_1\le1/64$ and all five other hazards $\le15/64$, handled by outer replay;
* $a_1\le1/64$ and at least one other hazard $\ge15/64$, discharged by this lemma.

Both split endpoints are exactly dyadic on the existing grids, so the overlap is harmless. Already-complete exterior subdomains need not be rerun. An implementation can test the third case on an entire closed interval box only if the first coordinate's **upper** endpoint is at most $1/64$ and some distinct coordinate's **lower** endpoint is at least $15/64$. To omit pieces one still needs a geometrically complete exact partition in the retained domain, respecting any mixed 6D/7D floor rounding.

This construction is valid only when the earlier (D) necessary strict-failure conditions and the MASS gain inequalities hold. In particular the claim (X) must remain a **disjunction**: prove the forced sign **or** rule out true $J_K>1$. It cannot be assembled as an unconditional exterior assertion about all ordered normalized prices. It also does not classify equality directly, but the separate argument perturbing the target $K_D$ upward converts a tight equality into a strict test, to which the wedge exclusion then applies unchanged.


## Strengthened four-pair driver

Independent re-execution of **verify_two_extreme_mass_multiple.py**, normalized SHA-256 80ac398301aab064f0364275850ff687ee7edb3c9f7dc31fda36dc7d4557cdbc, matched every reported count:

| Maximum low hazard | Minimum distinct high hazard | Calls | Leaves | Depth |
|---:|---:|---:|---:|---:|
| 1/64 | 15/64 | 24,539 | 12,270 | 18 |
| 1/36 | 15/64 | 317,997 | 158,999 | 26 |
| 1/32 | 121/512 | 81,395 | 40,698 | 22 |
| 10/256 | 123/512 | 31,309 | 15,655 | 19 |

Compared to the signed-correct standalone checker, the entire recursive gate is identical. Only the rational-threshold driver loop changes. On the $D=2^{36}$ grid the actual input pairs are $(1073741824,16106127360)$, $(1908874354,16106127360)$, $(2147483648,16240345088)$, $(2684354560,16508780544)$. Exact integer comparisons verify $20Z>3D$, $8(z+Z)<3D$ and $0<z<Z<D/4$ for all four pairs (here using grid ticks). These are enough for feasibility and signs throughout the product calculation; the variance argument is unchanged.

Only $1/36$ is nondyadic. Its cutoff is rounded upward, so the computed exclusion is slightly stronger than the stated mathematical range. At this same grid any closed partition endpoint no larger than that tick can invoke the low-hazard implication; another grid must compare its actual endpoint to the computed dyadic number, not merely to a rounded decimal. The unresolved complement must still be covered by an independent reduced-domain selector. No Python gate proves a complete first-hazard branch without that complement.


## Capped C++ 7D selector audit

The source **verify_first_hazard_octants_capped.cpp** has normalized SHA-256 f2d558fc7d2bcf3fdac815ce7cb0c87102016f941d18a4cee29ed5a11c7ccdcb. Independent text comparison against the previously audited uncapped octant checker finds no changes to the recursive sign operators or arithmetic. The only changes are input validation after the existing selector, the new endpoint cap, and labeling the output.

The selector accepts only cell 0 parts 0 (lower, optionally with original octant) and 1 (upper). For each entire root box use the actual integer upper endpoint of $a_1$ to select the cap on each of $a_2,\ldots,a_6$:

* original lower octants 0–5: $15/64$, since their upper endpoints are at most $\lfloor B/36\rfloor$;
* original lower octants 6–7, or the entire part 0 without subdivision: $121/512$;
* part 1: $123/512$.

The high bounds use integer products exactly divisible on $B=2^{36}$, the same scale as the Python driver. The nondyadic comparison uses the **floor**, which lies inside the Python proof's ceiling-expanded interval. All $a_1$ endpoints and all other lower endpoints, including $s^*$, are unchanged. Thus any mixture of passing capped and uncapped **7D** octants has identical first-coordinate coverage after invoking the Python exclusion for omitted points. No general mixed-grid 6D/7D substitution is implicit. This is a source and domain audit, not a claim that any new capped selector has passed a complete run.


The optional 6D capped-prefix source **six_bregman_modular_subtrees_capped.cpp**, normalized SHA-256 2a89e214ac872828676ec281349174fca1182d3290fa780be36caf2d006160ba, also passes source audit. Compared to the earlier uncapped prefix implementation, no operation changes before constructing the exact named DFS prefix root. At that point the new driver intersects this root with the three adjoining closed first-coordinate strips having edges $\lfloor B/125\rfloor,\lfloor B/36\rfloor,B/32,10B/256$, with $B=2^{40}$, and independently intersects the other coordinates with the appropriate Python-certified caps. Each floor breakpoint lies within its relevant proven low-hazard window even though the checker grids differ. No prefix split is changed retroactively; a root confined entirely to omitted wedges can be excluded only through the strict canonical criterion. This audit does not imply any new prefix execution has passed.


A further mixed-route source **verify_first_hazard_capped_prefix_union.cpp**, normalized SHA-256 497d852e3148ca7c5019403d1d3ca043cf94242cb2c29ebd0f2ecf5c21c786ce, inserts a 6D **containment** shortcut before the usual 7D gates. Independent recomputation of the old largest-width DFS splits confirms that the relevant original indices are $a_2,a_3,a_4,a_5,a_6$, in this order, at midpoint $141836999983$ in $2^{-40}$ units. The completed four prefix boxes are:

* d00000 and d00001 together: $a_2,a_3,a_4,a_5$ on the low side; $a_6$ unrestricted;
* d00011: $a_2,a_3,a_4$ low and $a_5,a_6$ high;
* d011: $a_2$ low, $a_3,a_4$ high.

For the currently visited **whole** 7D subbox, comparison of $16$ times its actual endpoints against the original $2^{-40}$ midpoint exactly detects these containments. The old roots require physical $a_i>1/125$, $a_i<1/4$ and $a_1\le10/256$; these all hold on the target. Thus the mismatch in the lower outward grid endpoints does not leave a physical gap. The shortcut relies on the completed original four prefix executions; it does not certify a new source execution by itself, and it cannot use a noncompleted prefix or mere intersection with any prefix.
