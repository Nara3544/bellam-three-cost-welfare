# A benchmark-debit refinement of arbitrary-rank deletion screens

**Scope.** Necessary conditions for a normalized strict high violation at a fixed comparison welfare $\tau=K/(1+K)$, with $k=m+1$ distinct seller costs and possibly bypassed or inactive high branches. The screen works for any nonempty set of deleted positive ranks and any certified lower bound $g\le\gamma_{k-|D|}$ with $g>\tau$. It does not assume the benchmark seller or witness is an optimizer, does not require profit ordering or activate every branch, and is not a global result.

Use adverse-welfare ties, including opt-out at zero maximal profit. Scale the canonical failing high value to $1$ and take seller costs $0=c_0<\cdots<c_m<1$, masses $f_i>0$ summing to one, original mean $M>0$, first-best gains $E(v)=\sum_i f_i(v-c_i)_+$, and welfare $W(v)=M+E(v)$. Start from the canonical strict high-test failure buyer given by [the finite-support theorem, construction (F)](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/finite-support/THEOREM.md#a-constructive-converse-with-at-most-2k1-buyer-values), counting one root with weight one at $1$ and the recursively constructed branches. The measure $Q$ need not have total mass one: if drawing a buyer law, divide *both* benchmark and reserve losses by the same positive total mass. The root and branch weights below refer to this unnormalized witness, not an arbitrary buyer for the seller. The [earlier screen](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/wave3/teamB_localization/TREE_DILUTION.md) drops the first-best debit of deleted and reassigned masses.

## 1. The strengthened score stays nondecreasing

Use [proportional prefix redistribution](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/wave3/teamB_localization/PREFIX_REDISTRIBUTION.md). For a nonempty subset $D\subseteq\{1,\ldots,m\}$, delete its ranks in descending order, spreading the current mass of each deleted rank across the lower prefix in proportion to its current masses. Put $F_i=\sum_{j\le i}f_j$. The final location law of a unit of original mass labeled $j$ is $\pi_j=\delta_{c_j}$ for $j\notin D$ and $\pi_j=\sum_{i<j}(f_i/F_{j-1})\pi_i$ for $j\in D$: at each stage previous deletions have scaled the lower prefix uniformly. Define the first-best debit
$$
d_j(v)=\max(v,c_j)-\int \max(v,x)\,d\pi_j(x).
$$
For every deleted rank $j$, $\pi_j$ is supported strictly below $c_j$, so $d_j(v)$ is nonnegative and nonincreasing: pointwise in $x<c_j$ the difference is constant for $v\le x$, decreases with slope $-1$ on $[x,c_j]$, and is zero above $c_j$. Since $W(v)>0$ is nondecreasing, $d_j(v)/W(v)$ is nonincreasing. To define $C_D(v)$, start a backwards scan with $s=0$ at the top, keep the largest intermediate value including zero, and for ranks $j=m,\ldots,1$ update $s\gets s+f_j(v-c_j)_+$ if $j\in D$ and $s\gets sF_{j-1}/F_j$ otherwise. Thus $C_D(v)/W(v)$ is the maximum of finitely many nonnegative linear combinations of $(v-c_j)_+/W(v)$ and is nondecreasing. Each such ratio is nondecreasing because $W(v)/v=\mathbb E\max(C/v,1)$ is nonincreasing for $v>0$, and $(v-c_j)_+/v$ is nondecreasing; the bound extends to $v=0$.

Consequently the **signed** score
$$
P_D(v)=\frac{C_D(v)-(1-g)\sum_{j\in D} f_j d_j(v)}{W(v)}
$$
is nondecreasing, although it can be negative. For each actual reserve, deletion multiplies the original seller CDF by a positive function of bid price that does not increase. Therefore it cannot move the adverse optimal bid upward: the previous maximizing price, when profitable, still weakly beats every higher bid; the previous opt-out requires no trade in either law. Consider an old bid covering exactly ranks through \(i\). The loss decrement from a deleted rank \(j>i\) is at most its weighted gain \(f_j(v-c_j)_+\) times the chance \(\pi_j\) lands at or below \(i\), because a portion that remains above the old bid misses a cost no larger than the old one. The chance equals \(\prod_{i<h<j,\ h\notin D}(F_{h-1}/F_h)\), following the prefix recursion for \(\pi_j\); a rank covered by the old bid contributes zero or less. If the buyer opts out, the decrement is nonpositive. Thus the scan bounds old-minus-new reserve loss by \(C_D(v)\) for every reserve at once.

Let \(T=\int W(v)\,dQ(v)\), and let \(T'=T-\sum_{j\in D}f_j\int d_j(v)\,dQ(v)\) be the corresponding benchmark for the merged seller. Since the root has value \(1\) and mass \(1\), under either seller its benchmark contribution is \(1\) and \(T'>0\). For a certified \(g\le\gamma_{k-|D|}\), the merged seller and normalized buyer have \(\inf_s \mathcal L_s'\le(1-g)T'\) in original (unnormalized) units. This holds also when the best reserve does not attain its supremum, using an infimizing sequence. If \(\rho\) is the original witness's best-reserve welfare ratio, then \(\inf_s\mathcal L_s=(1-\rho)T\). Applying the pointwise scan at the same sequence gives \((g-\rho)T\le\int W(v)P_D(v)\,dQ(v)\). Since the canonical witness has \(\rho<\tau\), the necessary inequality is
$$
(g-\tau)T < \int W(v)P_D(v)\,dQ(v)
$$
No simultaneous realization of the different maximizing scan pieces is required: they are pointwise upper bounds for every choice of a common reserve.

## 2. The canonical seller-only bound

Let $\theta_i$ denote the missed-cost cutoff for the root, i.e., the supremum of reserves strictly below the root value where the adverse bid is below $c_i$ (zero for an empty set). Let $I$ consist of active root children, meaning $n_K(\theta_i)>0$, and put $h=\max_{i\in I}\theta_i$. A strict high test forces $I$ to be nonempty. Here $n_K$ is the canonical prefix mass divided by $1-\tau$. The exact activity check for arbitrary seller data is $KE(\theta_i)>M$: until $KE(v)>M$, the zero envelope remains zero by the recursive descent, and a positive direct term at such a $v$ forces activity. This avoids needing the activation point below $c_1$. Set $z_i=f_i(1-c_i)$ and
$$
t_i=z_i(1+M/E(\theta_i)),\qquad
T_{\rm lo}=\max\left(1+\sum_{i\in I}t_i,\,\frac{K+1}{K-M/E(h)}\right).
$$
Every active branch welfare $T_i$ is at least $t_i$ by its first node, whose value lies below its cutoff and weight is $z_i/E(u_i)$. Every node in that branch has value at most $\theta_i$. Also $T\ge T_{\rm lo}$, with strict inequality in the second component: take a reserve strictly above all seller costs and branch values but below 1, so only the root trades efficiently and loss from descendants is at most $(T-1)E(h)/W(h)$. The strict failure loss exceeds $T/(K+1)$, giving the stated floor and positive denominator.

Since $W(1)=1$, monotonicity gives
$$
\begin{aligned}
(g-\tau)T &< P_D(1)+\sum_{i\in I} T_i P_D(\theta_i)\\
&\le T P_D(h)+P_D(1)-P_D(h)-
 \sum_{i\in I}t_i[P_D(h)-P_D(\theta_i)] .
\end{aligned}
$$
This calculation allows negative scores: the quantity multiplied by each lower branch mass is the nonnegative **difference** $P_D(h)-P_D(\theta_i)$. Bound the bracket by its positive part before replacing $T$ by $T_{\rm lo}$. The seller-only necessary condition becomes
$$
 g-\tau < U_D:=P_D(h)+\frac{\left[P_D(1)-P_D(h)-
  \sum_i t_i(P_D(h)-P_D(\theta_i))\right]_+}{T_{\rm lo}}.
$$
The result is never larger than the earlier TREE_DILUTION bound evaluated with the same branch/welfare floors. To see this without comparing signs of separate differences, express the formula as the maximum of $P_D(h)$ and
$$
 \frac{P_D(1)+\sum_i t_i P_D(\theta_i)+
 (T_{\rm lo}-1-\sum_i t_i)P_D(h)}{T_{\rm lo}}.
$$
All coefficients are nonnegative and the debit is a pointwise loss of score relative to $C_D/W$. A negative upper estimate is legal and immediately excludes a strict high failure. When all deleted costs are at least $h$, the old bound is the root-only $C_D(1)/T_{\rm lo}$. The new formula can be strictly smaller because the benchmark debit can remain positive below the deleted costs.

## 3. Exact strict improvement examples

Use the usual hazard coordinates $P_0=1$, $P_j=\prod_{i=1}^j(1-a_i)$, $q=P_m$, $c_j=1-P_jY_j$ for positive ranks, and $F_j=q/P_j$ including $F_0=q$. Thus $Y$ need not impose monotone high profits.

* Three costs: $a=(1/5,19/200)$, $Y=(23/25,24/25)$, $K=113/20$, $D=\{2\}$, and certified $g=67/77\le\gamma_2$ ([the pinned two-cost comparison](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/prover/PREFIX_REDUCTION.md)). The old upper is $162879/5468750$; the new $1195044623/76217968750$ lies strictly below the gap $30/1463$ while the old lies above it.
* Eight costs: at $K_*=204903/45097$, take $a=(78,78,89,29,69,85,51)/1000$ and $Y=(936,936,931,927,929,936,937)/1000$. This has strict bypasses, and all actual high cutoffs coincide at $63/1000$. Take $g=231/281$. Its validity here uses the **unrestricted** seven-cost theorem, not the family lower bound by itself: [the pinned seven-cost theorem](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/seven-cost/SHARP.md) proves $\gamma_7=\gamma_D$ (stated in §1, proof in §§3–5), and [the separate diagonal certificate](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/seven-cost/DIAGONAL-LOWER.md) proves $K_D\ge231/50$. Combining those gives $231/281\le\gamma_7$; the diagonal bound alone would not justify $g$ for a merged seller. This example uses that external computer-assisted theorem as a premise. The old screen upper is larger than $g-\tau=172257/70250000$ for **every** singleton deletion. With $D=\{4\}$, old upper lies above $4/1000$, while the new upper is below $1/10000$, hence strictly excludes a high-test failure at 1. The actual seller is only an illustration of screening power; this does not imply it passes the full fixed-seller test at all high values, or a uniform bound on any region.

Replay `python3 -B verify_debit_dilution.py` with assertions enabled. The standard-library checker uses exact fractions for both examples and the 2,059 monotonicity comparisons, including 1,100 with negative left scores. It also checks 2,022 direct reserve/value/deletion controls, computing the redistribution independently by descending mass moves and the score by the explicit cut sum. See [the audit](AUDIT.md). These checks supplement the analytic argument; they do not complete any global seller-domain cover.
