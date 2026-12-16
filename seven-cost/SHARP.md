# Seven seller costs: sharp guarantee and extremizer

**Computer-assisted proof.** This computer-assisted proof includes all selected producer completions, independent source and coverage audits, and independent replays of smaller gates. It is not an end-to-end formal proof, a full duplicate run of every exterior selector, or evidence of peer review.

## 1. Problem and conclusions

Use independent, nonnegative seller cost $C$ and buyer value $v$, finite means and strictly positive first-best benchmark $\mathbb E\max(C,v)$. For a deterministic reserve $r\ge0$ the buyer chooses a bid $p\ge r$ maximizing $(v-p)\Pr(C\le p)$, or opts out. The seller accepts at equality. Use adverse ties: least acceptance, including opt-out at zero profit. Welfare is the buyer's value upon trade and the seller's cost otherwise. Let $\gamma_7$ be the infimum, over laws with at most seven seller costs and any buyer law, of the supremum over reserves of expected welfare divided by the benchmark.

Write $K_D,\gamma_D$ for the explicit family quantities below and $k=462573/100000$. The [family proof](DIAGONAL.md) gives a **unique** minimizing family parameter and
$$
 \frac{82224527686805553773532258562829601032781477292846}{10^{50}}
 \le\gamma_D\le
 \frac{82224527686805553773532258562829601032781477292847}{10^{50}}.
$$
The rational family gives $\gamma_7\le\gamma_D$. The completed lower-bound verification and the separate equality analysis give:

1. $\gamma_7=\gamma_D$.
2. The adverse attaining pair is unique up to multiplying all costs and values by a common positive number. Its buyer has 33 distinct values.
3. For any well-defined profit-maximizing tie rule, imposing an additional buyer support cap $r$ preserves this worst-case **infimum** if and only if $r\ge33$. This is not an assertion of attainment with other tie rules.

The second and third statements require the separate equality argument in §6, not just a numerical value or uniqueness within the family. None of these statements covers eight or more seller costs.

## 2. Explicit family and upper bound

For $a_1,\ldots,a_6,x\in(0,1)$, let $P_0=1$, $P_i=\prod_{j\le i}(1-a_j)$, $q=P_6$, $s=1-x$. Put mass $q$ at $c_0=0$ and mass $f_i=q a_i/P_i$ at $c_i=1-P_i x$ for $1\le i\le6$. Set
$$
 M=\sum_i f_i c_i,\qquad E(v)=\sum_{i=0}^6 f_i(v-c_i)^+,\qquad f_0=q.
$$
For the buyer start at the root $(v,w)=(1,1)$. For each node and each positive cost $c_i<v$ attach a child
$$
 v'=c_i-\frac{a_i}{1-a_i}(v-c_i),\qquad
 w'=\frac{w f_i(v-c_i)}{E(v')}.
$$
Normalize the weights to a probability law after all children have been generated. Each child lies in $[s,c_i)$ and is at least $c_{i-1}$; thus the descending tree is finite, with positive denominators. The counting argument in [DIAGONAL §1](DIAGONAL.md) gives 33 distinct buyer values.

For each edge, the parent's lost gain on its corresponding missed cost, multiplied by the parent's weight, equals the child's weighted loss on shutdown. The cutoff is exactly the child value: positive-cost node profits are $qx-(1-v)F_i$ with $F_i=\sum_{j\le i} f_j$, so for $v\le1$ they are nonincreasing. The loss on an edge is counted at the parent below the cutoff and at the child above it; adverse ties cannot lower it at the cutoff. At reserve zero each edge contributes exactly once and the root is not shut down. Hence before normalization the best reserve has loss $L$ and welfare $B$, where
$$
 L=\sum_{v\ne1} w_v E(v)>0,\qquad
 B=1+M\sum_{v\ne1} w_v .
$$
Consequently
$$
 K_D=\inf_{(a,x)\in(0,1)^7}\frac{B}{L},\qquad
 \gamma_D=\frac{K_D}{1+K_D}=\inf_{(a,x)\in(0,1)^7}\frac{B}{B+L},
 \qquad\gamma_7\le\gamma_D .
$$
The [diagonal lower certificate](DIAGONAL-LOWER.md) and independent [rational witness](upper.py) give $231/50\le K_D<k$. The witness directly compares bids on 35 cuts, intervening intervals and the upper tail, 70 probes altogether. The finer [global family enclosure](DIAGONAL.md) is not needed for the sharp-value reduction in §§3–5.

## 3. A strict failure has an active, ordered high test

Suppose $\gamma_7<\gamma_D$ and choose an instance strictly below target $\gamma_D$. The [six-cost theorem](../six-cost/README.md) gives $\gamma_6>k/(1+k)$, so all seven costs are present with positive masses. We may assume their minimum is zero. Indeed, if the minimum is $b>0$, replace $C$ by $C-b$ and $v$ by $(v-b)^+$. Every new reserve corresponds to the original reserve larger by $b$. All raw welfare losses are unchanged and the benchmark decreases by $b$, remaining positive for a nondegenerate seller. For $v<b$ both losses vanish; for $v\ge b$ the relevant profits, gains and trade sets are unchanged. Apply the [finite-seller criterion](../finite-support/THEOREM.md) to this new instance with **its own shifted mean**, as opposed to simply changing coordinates for a fixed original seller.

Set $K=K_D$, $\lambda=1/(1+K)$. Write $N_K$ for the canonical reserve prefix and $n_K=N_K/\lambda$. With $\theta_i(v)$ the supremum of the initial missed-cost reserve interval for $c_i$ (zero if empty), $n_K$ is the nonnegative running maximum, recursively through the cost steps up to $c_6$, of
$$
 K+\frac{\sum_{0<c_i<v} f_i(v-c_i)n_K(\theta_i(v))-M}{E(v)} .
$$
The bound $N_K(c_6)\le1$ holds for **every** $0<K\le k$. Otherwise the low-test converse would give a buyer supported on $[0,c_6]$ strictly violating $K/(1+K)$ uniformly in all reserves. Condition away the top seller atom. Bids that also trade that atom cannot profit here and opt-out breaks ties at zero. Other profitable choices all rescale by the same factor. Thus the original losses equal $F_5$ times the conditional losses, and the original benchmark is at least $F_5$ times the conditional benchmark. This contradicts the six-cost guarantee. In particular $n_K\le K+1$ through $c_6$.

By the high-test criterion a failure therefore occurs at a finite $h>c_6$. Divide monetary quantities by this $h$, so $h=1$ and first best at the tested high type equals one. This does not require a maximum of the original buyer support. The test becomes
$$
 J_K=\sum_{i=1}^6 f_i(1-c_i)n_K(\theta_i(1))>1.
$$
All the following necessary conditions apply to a strict high-test failure at **any** $0<K\le k$, not only to $K_D$:

* The thresholds are nested. The [multiple-inactive exclusion](INACTIVE-MULTIPLE.md) and [one-inactive exclusion](INACTIVE-ONE.md) exclude any inactive contribution. An entirely inactive score is zero. These exclusions allow skipped bids in the active suffix.
* Group the positive nodes by repeatedly taking the first maximizer of $(1-c_i)F_i$ in the remaining suffix and ending the next block there. The [bypass certificate](BYPASS.md) excludes any block of length greater than one under full activity; choosing the first maximizer retains all tied adjacent nodes.
* The remaining ordered case has $a_i=f_i/F_i$, $P_i=q/F_i$, $q=f_0$, with $P_i=\prod_{j\le i}(1-a_j)$. Set
$$
 Y_i=(1-c_i)/P_i,\qquad W_i=a_iY_i,\qquad U_i=1-P_{i-1}Y_i,\qquad s=1-Y_1 .
$$
Then $1>Y_1\ge\cdots\ge Y_6>0$, $\theta_i(1)=U_i$, $c_{i-1}\le U_i<c_i$, and $J_K=q\sum_iW_i n_K(U_i)$. In particular $0<s<c_1$ and $Ks>d=M/q$, since $n_K(s)=\max(0,K-d/s)$.

The branch partition is exhaustive: it first counts vanishing **contributions**, not skipped nodes, and only then distinguishes bypasses from fully ordered profits. Equality of consecutive profits does not create another branch.

## 4. Ordered localization and the physical exterior gate

Write
$$
 A=\sum_i a_i,\quad S=\sum_i W_i,\quad t=1-S/A,\quad V=1+S,\quad d=q^{-1}-V,
 \quad R_i=Y_{i+1}/Y_i\quad(i<6).
$$
Here $V$ is a dimensionless gain normalization, not a buyer value. The following necessary conditions restrict the domain of any strict failure:
$$
 \frac1{125}<a_i<\frac14,\qquad
 \frac38<A<\frac34,\qquad
 \frac1{37}<s\le t<\frac9{32},\qquad
 \frac34<R_i\le1,\qquad
 ks>d,\qquad (k+1)qS>1 .                                      \tag{D}
$$
The dependencies are as follows:

* [Small switch](SMALL-SWITCH.md) provides the elementary ordered gain bound; [first-step separation](SMALL-SWITCH-TAIL.md) applies next. In the latter proof use $R=37$ instead of 38 and [the corresponding checker](verify_small_switch_tail_37.py), which also checks the preliminary AM–GM cutoff at $A=1/2$. The output is 58,389 leaves, depth 39.
* [Profit drops](PROFIT-DROP.md) and the [stronger split bound](PROFIT-DROP-STRONG.md) imply $R_i>3/4$ for all five ratios.
* [Mass localization](MASS.md), using the [logarithmic penalty](logarithmic_penalty.md), gives the bounds on $A,t$ and the upper bounds on each $a_i$.
* [Deletion of a small atom](FLOOR.md) uses the separate [six-cost forced inequality](SIX-FORCED-AUX.md), not merely the true six-cost guarantee. Use the [tightened version](FLOOR-AUDIT.md) with $z_0=1/125$ and [its checker](verify_floor_125.py), 704 leaves, depth 17. The weaker $1/128$ bound alone is not sufficient for an exterior test starting at $1/125$.
* Activation and $n_K\le K+1$ give the two final strict inequalities of (D).

For clarity define the **unrelaxed forced majorant** at $k$ as in [the ordered recurrence](../six-cost/ORDERED.md), with six positive costs rather than five. Set
$$
 D_i=1-Y_i+\sum_{j<i}W_j,\qquad Z_i=D_i+W_i,\qquad
 A_0'=0,\quad L_0=d ,
$$
$$
 A_i'=A_{i-1}'+a_i(k-L_{i-1}/Z_i),\qquad
 L_i=(1-a_i)L_{i-1}+a_i k Z_i,\qquad
 F=q\sum_i W_i(k+A_{i-1}'-L_{i-1}/D_i).
$$
Indeed $e(v)=E(v)/q$ satisfies $e(U_i)=D_i$, $e(c_i)=Z_i$. On $[c_j,c_{j+1}]$ the function $h(v)=k+A_j'-L_j/e(v)$ solves the unclipped recursion with the lower coefficients evaluated at their respective costs instead of missed-cost cutoffs. It is continuous, strictly increasing and positive from $s$ onwards by $ks>d$. Inductively, $n_K(\theta_i(v))\le n_K(c_i)\le h(c_i)$, so the true clipped running prefixes at the high switches are at most $h(U_i)$. Hence $J_K\le F$ for the active strict-failure test. We have **not** replaced $Z_i$ by $D_{i+1}$ in the $A_i'$ updates.

Use the normalized deficit and first-coordinate matched diagonal switch
$$
 \mathcal R=\frac{1-F}{kqV},\qquad
 z_i=Z_i/V,\qquad
 s^*=\frac{(1+A)z_1-a_1}{1-a_1+A z_1}.
$$
The diagonal at $s^*$ uses the same hazards $a_i$, with every $Y_i^*=1-s^*$. Its first normalized coordinate agrees with the physical one. Since
$z_1=[s+a_1(1-s)]/[1+A(1-t)]$ and the diagonal expression is increasing in its switch, $s\le s^*\le t$. Write
$$
 \mathcal A = [10,22]\times[12,26]\times[14,30]\times[16,32]\times[18,34]\times[18,36],\qquad
 \mathcal C=\mathcal A\times[19,28].
$$

**(X) Physical exterior gate.** For every ordered profile in (D), if $256(a_1,\ldots,a_6,s^*)\notin\mathcal C$, the certificates either give $\mathcal R\ge0$, or directly exclude $J_K>1$ for all $0<K\le k$ with $Ks>d$. In particular a discarded subbox satisfying $(k+1)qS\le1$ excludes true strict failure directly; it need not satisfy the forced sign. There are two disjoint logical tasks:

* outside the hazard box, $256a\notin\mathcal A$, all admissible switches;
* inside the hazard box, $256a\in\mathcal A$, but $256s^*<19$ or $256s^*>28$.

Here is how the physical certificate is assembled. The [logarithmic tangent and curvature lemma](log_bregman.md) and [independent source audit](TANGENT-AUDIT.md) supply the bounds used on each box. In the first-exit partition, the two tails of hazard $a_j$ are numbered $2j-2$ and $2j-1$; all earlier hazards are in their contact intervals, and later hazards retain the entire admissible range. The remaining two selectors 12 and 13 have every hazard in its contact interval and take the low and high tail of the matched switch. Boundaries are included on both sides. These fourteen selectors and the closed contact box have no gap.

* The six-dimensional checks use the [arbitrary radial reference inequality](log_bregman.md), which pays for both radial error and unfavourable order multipliers by positive curvature. The trial is selected per box and does not bound or restrict the physical switch. In particular [selector 3](SIX-AFFINE-CELL3.md) covers every ordered profit vector in its hazard slab.
* The seven-dimensional checks use the matched first coordinate. If all corrected order multipliers are nonnegative, the separate [diagonal Bernstein sign](INNER-TANGENT.md) suffices on an exterior cell. Otherwise one must pay explicitly for the adverse order terms, or for both those terms and a radial shift at another reference. The [exterior proof and replay table](OUTER-AFFINE.md) specifies the bounds and selector sources. Merely proving the sign at unequal reference trials would not prove (X).

The following are the completed calls and maximum depths. For a sliced selector the count is the sum of all subruns. Each call count must arise from an exhaustive successful search, **not** an elapsed-time progress report. Only cells contained in the contact box could defer; none of the listed exterior runs deferred a cell. Arithmetic exceptions are not sign certificates and must be subdivided.

| Selector | Source suffix or method | Calls | Depth |
|---:|---|---:|---:|
| 0, upper part | first_hazard_slices 0 1 | 37,106,559 | 35 |
| 0, lower octant 1 | capped switch slices 0 0 1 b, all six | 53,873,216 | 35 |
| 0, lower octant 2 | capped switch slices 0 0 2 b, all six | 42,114,676 | 35 |
| 0, lower octant 3 | capped switch slices 0 0 3 b, all six | 34,730,520 | 35 |
| 0, lower octant 5 | capped switch slices 0 0 5 b, all six | 24,488,472 | 32 |
| 0, lower octant 6 | first_hazard_octants 0 0 6 | 31,228,913 | 35 |
| 0, lower octant 7 | first_hazard_octants 0 0 7 | 26,939,045 | 35 |
| 0, lower octant 0 | capped switch slices 0 0 0 b, all six | 69,962,426 | 40 |
| 0, lower octant 4 | capped switch slices 0 0 4 b, all six | 28,953,634 | 32 |
| 1 | v3 | 22,331,075 | 33 |
| 2 | bands, five subruns | 11,978,157 | 30 |
| 3 | 6D modular | 18,888,583 | 36 |
| 4 | v21 | 6,025,725 | 32 |
| 5 | v14 | 5,857,191 | 33 |
| 6 | v11 | 3,243,511 | 30 |
| 7 | v11 | 4,545,005 | 32 |
| 8 | slice, four subruns | 741,906 | 26 |
| 9 | v10 | 2,015,977 | 30 |
| 10 | v10 | 296,415 | 26 |
| 11 | v10 | 925,481 | 28 |
| 12 | switch | 2,205,689 | 24 |
| 13 | switch | 1,919 | 14 |

Selector 0 uses upper $[1/32,10/256]$ and eight consecutive closed lower first-hazard octants from $\lfloor B/125\rfloor/B$ to $1/32$, with $B=2^{36}$. The full uncapped octants are 6, 7; the switch-sliced ones are 0, 1, 2, 3, 4, 5. In each sliced octant the six adjacent closed $s^*$ intervals have endpoints
$$
 \big(\lfloor B/37\rfloor/B,\ 14/256,\ 18/256,\ 22/256,\ 27/256,\ 39/256,\ 9/32\big).
$$
All 36 capped roots use the original first-coordinate bounds. Since their first-hazard upper endpoints are at most $1/36$, the [two-extreme cap](TWO-EXTREME-MASS.md) excludes any omitted wedge $a_i>15/64$ for $i\ge2$ at a true strict failure. This is not unconditional forced sign on those wedges. The [four completed 6D prefixes](MIXED-PREFIX-UNION.md) are reused only by exact full containment, not by splicing different grids. See the [terminal inventory](CELL0-COMPLETE.md) and the [independent audit](CELL0-COVERAGE-AUDIT.md) for all counts and evidence types. Octants 1 and 5 use new raw terminals, not historical incomplete provenance. Complete cell 0 has 349,397,461 credited calls and depth 40, excluding prerequisites and duplicate attempts.

For selector 2 the internal cutpoints are $(17,22,29,39)/256$; the extreme bands retain the true enclosures of $1/37$ and $9/32$. The four subruns for selector 8 use identical integer endpoints at each shared boundary. The sum tests impose only the necessary conditions (D); their use on a box disjoint from that domain cannot discard a strict failure. This establishes (X).

**Interior, proved separately.** By (X), every strict failure has $256(a,s^*)\in\mathcal C$ and $\mathcal R<0$. [The inner logarithmic tangent certificate](INNER-TANGENT.md) then gives
$$
 256a\in\mathcal A,\qquad 17/256<s\le28/256,\qquad R_i>63/64.
                                                               \tag{P}
$$
This uses a global bound $\mathcal R^*\ge-172/462573$ on the diagonal, tangent inequalities in normalized log coordinates, and quantitative bounds for profit drops and $s^*-s$. It does not equate the physical switch $s$ to its matched reference $s^*$. The two are distinct until the profits are proved equal.

## 5. Local ascent and cancellation at the proposed target

Use $K=K_D$. The closed version of (P), with $K_Ds\ge d$, is contained in the initial box of the [mixed-direction lemma](LOCAL.md). Its initial switch extends up to $29/256$, and its derivative checks use the larger interval up to $32/256$. Holding $K_D$ and the hazards fixed, the lemma transports any score $J_{K_D}\ge1$ to a diagonal profile with active switch $s\in[17/256,32/256]$ without decreasing its score, and with strict increase if the starting profile is not diagonal. This is not a global fixed-switch flattening claim.

At the final diagonal the same lemma gives the raw prefix without clipping through $U_6$. Put $x=1-s$. Every nonroot node of the tree in §2 lies in $[s,U_6]$, its children are the true missed-cost cutoffs, and the first generation is precisely $U_1,\ldots,U_6$. Multiplying the raw equation at a nonroot node by $w_v E(v)$ gives
$$
 w_v E(v)n_{K_D}(v)=K_D w_v E(v)-M w_v
       +\sum_{\text{children }u} w_u E(u)n_{K_D}(u).
$$
Summing over nonroot nodes cancels all terms below the first generation; by the edge weights the remainder on the left is the high score. Thus
$$
 1-J_{K_D}=B-K_D L\ge0 .
$$
The inequality is the definition of $K_D$ and requires no decimal approximation. A strict failure cannot reach this diagonal. This proves $\gamma_7=\gamma_D$.

## 6. Separate equality and support argument

Use the equality in §5 and the unique family minimizer from [DIAGONAL](DIAGONAL.md). Every adverse attaining seller has exactly seven costs by the strict six-cost gap, and its minimum cost is zero: otherwise the shift of §3 would strictly improve the positive worst fractional loss. By [ADJACENT §§1–2](../continuous/ADJACENT.md) and [UNIQUE-BUYER §1](../continuous/rate/UNIQUE-BUYER.md), at least one tight high type exists for such a seller. We must classify **every** tight high type, not just a preselected atom.

Take any tight $h>c_6$ and normalize it to one. Its score is $J_{K_D}=1$. For every $K_D<K'\le k$ all missed-cost cutoffs are unchanged, and induction over the cost steps in the running maximum gives
$$
 n_{K'}(u)\ge n_{K_D}(u),\qquad
 n_{K'}(u)\ge n_{K_D}(u)+(K'-K_D)\quad\text{if } n_{K_D}(u)>0 .
$$
Indeed each raw expression increases by at least $K'-K_D$ since the lower coefficients have nonnegative weights. Supremizing over the same interval and clipping at zero preserves this increment wherever the original value is positive. At least one term in the tight score is positive, so $J_{K'}>1$. Hence §§3–4 localize this **same** seller and high type to (P). They also give $K's>d$ for every $K'>K_D$ sufficiently close to $K_D$, whence $K_Ds\ge d$. No equality case was discarded by applying a strict-failure certificate at its original parameter.

Now [LOCAL](LOCAL.md) applies on the closed active set. A nondiagonal equality would give a strict diagonal failure, impossible by §5. So all positive costs have equal profits $F_i(1-c_i)=qx<q=F_0$. Equality in the cancellation identity forces $B/L=K_D$. The family minimizer is unique, so the normalized seller parameters are unique. This applies at every tight $h$ and gives the first hypothesis of the [buyer uniqueness lemma](../continuous/rate/UNIQUE-BUYER.md).

For the second hypothesis, still in normalized units, the lemma's endpoints are $a=1-(1-c_6)/F_0=s$ and $b=c_5=U_6$. Strict activation $d<K_Ds$ follows directly from the enclosing box in [DIAGONAL §4](DIAGONAL.md). The following exact check uses the upper bound for $1/q$ and the lower bound for $x\sum_i a_i$ separately:

~~~sh
python3 -B - <<'PY'
from fractions import Fraction as F
from math import prod
lo = [F(i,2**17) for i in (7378,9380,10832,11875,12695,13423,119710)]
hi = [F(i,2**17) for i in (7381,9383,10835,11878,12698,13426,119713)]
dmax = 1/prod(1-u for u in hi[:6])-1-lo[6]*sum(lo[:6])
assert dmax < F(1,4) < F(231,50)*(1-hi[6])
print("PASS: strict activation at the unique family minimizer")
PY
~~~

Thus $E(\ell)=M/K_D$ has solution $\ell=d/K_D<s<c_1$. On $[\ell,s]$, $n_{K_D}(v)=K_D-d/v$ is strictly increasing; on $[s,c_5]$ strict increase follows from [LOCAL §2](LOCAL.md). Hence $N_{K_D}$ is strictly increasing through the required interval. The uniqueness lemma identifies the only adverse worst buyer for the normalized seller, necessarily the attaining 33-value tree in §2. This proves the asserted uniqueness of the whole adverse pair up to common scaling, not just of the seven diagonal parameters. Finally [SHARP-BUYER-SUPPORT](../continuous/rate/SHARP-BUYER-SUPPORT.md) applies with $1+2^{7-2}=33$. Its compactness step is essential to exclude equal infima below 33, and its perturbation step handles nonadverse rules. No claim about the required support for arbitrary nonextremal sellers follows.

## 7. Replay inventory

The supporting mathematical results are [the canonical criterion](../finite-support/THEOREM.md), [six-cost theorem](../six-cost/README.md), and for the corollaries [ADJACENT](../continuous/ADJACENT.md), [UNIQUE-BUYER](../continuous/rate/UNIQUE-BUYER.md) and [SHARP-BUYER-SUPPORT](../continuous/rate/SHARP-BUYER-SUPPORT.md). The six-cost theorem has its own replay instructions. This is a computer-assisted argument, **not** an end-to-end formal proof.

From a directory with the named sources, use Bash, Python 3.10+ with NumPy, and a C++20 compiler with OpenMP, signed 128-bit integers and undefined-behavior sanitizer support. Keep all assertions enabled; require successful termination of both ends of every pipe and compare the counts to the cited component notes. The [normalized digest list](SOURCE-SHA256.txt) covers the mathematical program sources and the optional independent diagnostic sources, using exactly one final LF; the digest check is an integrity aid, not evidence that the programs passed. The current two floor sources and the signed mass source use zero-clamped intercept bounds when multiplying by upper-rounded $C=k+1$; their historical identities and unchanged replay counts are recorded in the [source audit](CELL0-COVERAGE-AUDIT.md). The weaker small-switch, profit-drop and hazard-floor runs are included for provenance; the final strengthened checks are the ones supplying (D). Run the small exact strict-activation check in §6 separately.

~~~sh
set -eo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=4
python3 -B verify_sources.py
# Archive-only integrity/geometry checks; not substitutes for the signed search:
python3 -B verify_cell0_raw_logs.py
python3 -B verify_cell0_fresh_octants.py --require-complete

# Witness and unconditional diagonal bracket
python3 -B upper.py
python3 -B verify_diagonal_lower.py

# Inactive prefixes and all-active bypasses
python3 -B verify_inactive_multiple.py
g++ -std=c++20 -O3 -march=native -fopenmp cone.cpp -o cone
python3 -B verify_inactive_one.py | OMP_NUM_THREADS=3 ./cone
g++ -std=c++20 -O3 -march=native -fopenmp bern.cpp -o bern
python3 -B verify_bypass.py | ./bern

# Ordered domain gates
python3 -B verify_small_switch.py
python3 -B verify_small_switch_tail.py
python3 -B verify_small_switch_tail_37.py
python3 -B verify_profit_drop.py
python3 -B verify_profit_drop_strong.py
python3 -B verify_mass_signed.py
g++ -std=c++20 -O3 -march=native -fopenmp verify_six_forced.cpp -o verify_six_forced
python3 -B verify_six_forced.py | ./verify_six_forced
python3 -B verify_floor.py
python3 -B verify_floor_125.py

# Diagonal comparison signs and physical inner contact
g++ -std=c++20 -O3 -march=native -fopenmp verify_radial.cpp -o verify_radial
python3 -B verify_diagonal_localization.py | ./verify_radial
g++ -std=c++20 -O3 -march=native -fopenmp verify_radial_bound.cpp -o verify_radial_bound
python3 -B verify_radial_bound.py | ./verify_radial_bound
g++ -std=c++20 -O3 -march=native -fsanitize=undefined -fno-sanitize-recover=all verify_inner_tangent.cpp -o verify_inner_tangent
./verify_inner_tangent

# Exterior (X): mixed 6D/7D first-exit cells
g++ -std=c++20 -O3 -march=native six_bregman_modular_extended_candidate.cpp -o modular
for variant in v3 bands v21 v14 v11 slice v10 switch; do
  g++ -std=c++20 -O3 -march=native "verify_outer_affine_${variant}.cpp" -o "outer_${variant}"
done
g++ -std=c++20 -O3 -march=native verify_first_hazard_slices.cpp -o first
./first 0 1
g++ -std=c++20 -O3 -march=native verify_first_hazard_octants.cpp -o octants
for j in 6 7; do ./octants 0 0 "$j"; done

# Exact hypotheses of the new capped 7D checker:
python3 -B verify_two_extreme_mass_multiple.py
g++ -std=c++20 -O3 -march=native six_bregman_modular_subtrees.cpp -o six_prefixes
for p in d00000 d00001 d00011 d011; do ./six_prefixes 0 "$p"; done
g++ -std=c++20 -O3 verify_first_hazard_capped_switch_slices.cpp -o switch_slabs

# All 36 capped slices; no partial or optional subroot is counted.
for j in 0 1 2 3 4 5; do
  for b in 0 1 2 3 4 5; do ./switch_slabs 0 0 "$j" "$b"; done
done
./outer_v3 1
for j in 0 1 2 3 4; do ./outer_bands 2 "$j"; done
./modular 3
./outer_v21 4
./outer_v14 5
for c in 6 7; do ./outer_v11 "$c"; done
for j in 0 1 2 3; do ./outer_slice 8 "$j"; done
for c in 9 10 11; do ./outer_v10 "$c"; done
for c in 12 13; do ./outer_switch "$c"; done

# Local transport and strict prefix monotonicity
g++ -std=c++20 -O3 -fsanitize=undefined -fno-sanitize-recover=all verify_local.cpp -o verify_local
./verify_local

# Family global minimizer and enclosure
g++ -std=c++20 -O3 -march=native -fopenmp verify_diagonal_localization.cpp -o coarse
python3 -B verify_diagonal_localization.py | ./coarse
g++ -std=c++20 -O3 -march=native verify_mvt.cpp -o mvt
python3 -B verify_mvt.py | ./mvt
python3 -B verify_diagonal_hessian.py
~~~

The unsliced historical six-dimensional prototype is not a substitute for the modular runs above: it reached its own resource limit and is not used as proof. All claims here are for the stated finite-support problem, not a theorem for every larger number of costs.
