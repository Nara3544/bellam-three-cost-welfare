# An explicit full-profile neighborhood at the eight-cost milestone

**Statement.** Set $K=204903/45097$ (target welfare $819612/10^6$). Using hazards
$(476,598,692,761,813,858,898)/10^4$ and diagonal profit parameter $x=9167/10000$, set $P_i=\prod_{j\le i}(1-a_j)$, $\bar c_i=1-xP_i$ for $i\ge1$, $\bar c_0=0$, and $\bar F_i=P_7/P_i$. Suppose an arbitrary seller has
$$
 c_0=0,\quad F_7=1,\quad
 |c_i-\bar c_i|\le 1/54000000\ (1\le i\le7),\qquad
 |F_i-\bar F_i|\le1/54000000\ (0\le i\le6).
$$
All costs and cumulative masses automatically remain strictly ordered. At the target, both bounds of the true canonical criterion pass with strict margin, covering **every buyer value under adverse tie-breaking**. Consequently every buyer law with finite mean admits a reserve achieving welfare at least $819612/10^6=0.819612$ times first-best welfare. Positive costs and cumulative probabilities are allowed to move independently; this includes nearby ordered strict drops and bypass profiles. The result is local and does not assert global eight-cost welfare. It is distinct from a qualitative exclusion of unordered sellers at a fixed high type, and from diagonal-only boxes.

## 1. Adjacent cutoff validity and raw increase below the largest cost

For a fixed physical seller, write $M=\sum f_i c_i>0$, $E(v)=\sum f_i(v-c_i)^+$, $q=F_0$, and $n=N_K/\lambda$ with $\lambda=1/(1+K)$. Let $p_i(v)=F_i(v-c_i)$ and $t_i(v)=v-(v-c_i)F_i/F_{i-1}$. For all positive ranks the profit lines $p_i$ are strictly decreasing in $i$ on $0\le v\le v_-=1-110/(54\cdot10^6)$: the checker bounds their differences at $v_-$ and larger-index slopes are larger. Additionally, whenever $c_i\le v\le c_7$, the lower bound $t_i(v)>c_{i-1}$ holds (including $i=1$ with $c_0=0$), checked by substituting the upper endpoint of each cost step. Also $t_i(v)\le c_i$ in this range. Thus the exact missed rank-$i$ cutoff for $c_i<v\le c_7$ is the adjacent formula $t_i(v)$: on the lower reserve cell it compares against the most profitable higher bid $p_i$, and the cutoff belongs to that lower acceptance cell. The cutoff comparison includes the current reserve offer and all possible higher cost bids. Ties at $v=c_i$ multiply zero gain.

The recursion
$$
r(v)=K+\frac{-M+\sum_{0<i\le j}f_i(v-c_i)n(t_i(v))}{E(v)}
$$
on the step $c_j<v<c_{j+1}$ defines the raw input to the canonical running maximum. On the initial step the envelope is $(K-M/(qv))_+$. The following exact sufficient inequality inductively makes each later raw step strictly increasing:
$$
F_jM-E(v)\sum_{i\le j} f_i(v-c_i)(F_i-F_{i-1})K/E(t_i(v))>0 .
$$
Indeed assume all earlier envelope pieces nondecreasing and $0\le n'(u)\le K F(u)/E(u)$ almost everywhere. When differentiating $E(v)r(v)$, the derivative of the child cutoff is $-(F_i/F_{i-1}-1)$. In the resulting derivative for $E(v)^2r'(v)$, besides $F_jM$ and those negative derivative terms, the sum of the direct gain derivatives has nonnegative covariance (include rank zero with score zero): its coefficients are $f_i[E(v)-F_j(v-c_i)]$, which sum to zero, increase after division by $f_i$ in $i$, and pair with nondecreasing child scores because the children lie in ordered earlier cells. This proves the displayed sufficient inequality. Once the raw value is nondecreasing, the raw normalized derivative $E(v)r'=F_j(K-r)+\sum f_i n_i+\sum f_i(v-c_i)n_i't_i'$ is at most $KF_j$, since $0\le n_i\le r$ on an active step; on an inactive segment the envelope is zero. Continuity at cost boundaries follows by the new rank's zero gain and unchanged preceding cutoff formulas. These statements reproduce the monotonic shortcut of the existing canonical interval solver, with rational endpoints directed outward. The certificate checks every lower margin is greater than $83/1000$, bounding the positive $v-c_i$, $E(v)$ and decreasing-cutoff denominators at the favorable endpoint. It also checks the first child's argument is above the base activation point for every parent inside any higher step. Therefore the true envelope is given by the finite adjacent raw recursion with the initial positive part and no unknown interior maximum. The low test gives $n(c_7)<47/10<K+1$.

## 2. Interval evaluations and the high-value cover

For a high bin $[L,H]$ (restrict to physical high types $v>c_7$), compare **all** lower acceptance cells with every higher cost bid. A lower rank $j<i$ can be discarded if an interval upper bound for $p_j(L)$ is below a lower bound for some $p_k(L)$, $k\ge i$; since $F_j<F_k$, that defeat persists for every $v\ge L$. If all such $j$ are discarded, rank $i$ is never missed. Otherwise choose the largest remaining $j$. An upper bound on every cutoff is the minimum of $c_i$ and the caps
$$
\left[L-(L-c_k)F_k/F_j\right]_+\qquad(k\ge i),
$$
with a nonnegative cap at zero as appropriate. The expression decreases in the parent value and increases when replacing the actual lower acceptance by a larger $F_j$, provided $v-c_k\ge0$, which is true for the physical high types. At the very first bin $L$ can be slightly below its actual seller top: for each $k$, evaluate at the true $v>c_7\ge c_k$ first, use the acceptance ordering there, and only afterward decrease the affine argument from $v$ to $L$. Thus the bound remains valid without pretending $L$ itself is a high buyer for all sellers.

For any cutoff upper bound $U$, use the **physical** input $\min(U,c_i)$, which bounds $T_i(v)$ and lies in $[\min(U,c_i^{\rm lo}),\min(U,c_i^{\rm hi})]$. The recursive code encloses $n$ on this complete interval, not just at the shared supremum. This keeps the argument sound if $U$ lies beyond the true $c_i$, avoiding any unstated extension there. Only preceding ranks can contribute at this physical input; if it is below other cost lows, the maximum rank is further reduced. Positive parts of gains allow the evaluation enclosure to intersect adjacent cost cells. Each recursive child is a genuine affine cutoff whose interval enclosure is clipped at the relevant cost upper, and all rank indices descend. The high gain divided by $v$ is increasing, so its upper bound is $f_i(1-c_i/H)$. For the low test likewise use the actual interval for $c_7$ itself as the evaluation input (not its common upper endpoint). All actual $E(v)>0$, and strict positive denominator enclosure guards are applied.

The central strip $[v_-,v_+]=[1-110/(54\cdot10^6),1+110/(54\cdot10^6)]$ has high score $<999999982/10^9$. From the lower endpoint of the possible seller top through $19/20$, eight adjacent high bins with shared endpoints each pass with score $<984/1000$. On $[v_+,8]$ one wide bin suffices: many lower bids are ruled out already at $v_+$ and the high score upper bound is $<696/1000$. Above 8 the best partial bid earns strictly less than the full bid, because $8 f_7>c_7$, so the high score is zero.

The remaining interval $[19/20,v_-]$ has strictly ordered positive bid profits, as checked above, and its high cutoffs stay strictly between their adjacent costs. Therefore the true high score uses the exact adjacent raw recursion there. The derivative lower bound of $354/1000$ is evaluated by recursive rational interval differentiation and hence it is enough to check the central strip's left edge. For the derivative formula, actual descendant values in the physical tree stay in their rank cells; an arithmetic interval covering one such value may cross its upper cell endpoint because of dependency, but the code evaluates the **known actual cell's rational formula** throughout the interval, never switching branches. The first cell is verified active for every such evaluation. This produces a true interval enclosure even when the interval contains artificial points outside the actual cell. The explicit cutoff rank guards at every high and nonroot evaluation ensure the correct active branch, including activation in the initial cell; no zero-price dominance assumption is needed beyond what those guards imply. The adjoining bins have shared closed endpoints so no seam is skipped.

## 3. From the two bounds to the welfare guarantee

Put probability mass $\lambda\,dn$ on reserves below $c_7$ and put the remaining mass at $c_7$. This is possible because $n$ is continuous and nondecreasing, $n(0)=0$, and $n(c_7)<K+1=1/\lambda$. For $0<v\le c_7$, writing $\Sigma(v)=\sum_{0<c_i<v}f_i(v-c_i)n(t_i(v))$, the expected loss is
$$
\lambda\,\Sigma(v)+E(v)(1-\lambda n(v))
\ \le\ \lambda(M+E(v)).
$$
Here a reserve at least $v$ shuts the buyer out under adverse ties, while below $v$ the missed costs are exactly those tracked by the cutoff terms. An isolated equality at a cutoff has no reserve mass; the atom at $c_7$ is accounted for by the shutout term when $v=c_7$. The inequality follows from $n(v)\ge r(v)$; a value $v=0$ has no gains to lose. For $v>c_7$, the atom at $c_7$ loses nothing. The remaining expected loss is $\lambda v S_K(v)$, where
$$
S_K(v)=\sum_{i>0} f_i(1-c_i/v)n(T_i(v)).
$$
The high-value cover shows $S_K(v)<1$, and first-best welfare at a high type is $v$. Thus the same reserve distribution protects every buyer value. Averaging over any buyer law gives a deterministic reserve with the stated welfare guarantee. The strict certificate inequalities refer to the low mass cap and the high score; individual low-type constraints may be tight.

## Replay

Run `python3 -B verify_local_profiles.py`. All signs and interval endpoints use Python's standard-library exact Fraction arithmetic. No external installation, binary build, solver or floats are needed. The proof uses the canonical finite-seller test and the explicit affine missed-rank comparisons only. The profile box is microscopic (radius about $1.85\cdot10^{-8}$), and no claim is made that this radius is close to optimal.
