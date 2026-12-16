# Independent hostile audit of the unrestricted finite-support lower coefficient

**Verdict: PASS conditional on the stated public prerequisites.** Reviewed the 19,201-byte lower manuscript of 2026-12-16 02:02:43 UTC, §§1–6. I found no genuine gap. The matching upper construction is audited separately; the present audit does not establish any exact finite $k\ge5$ value. This is mathematical cross-checking, not external peer review, a formal proof, or a certified numerical enclosure of the coefficient.

## 1. Quantifiers, scale and compactness

For each finite optimum, [ADJACENT §2](../ADJACENT.md) provides an actual attaining buyer with a single high atom (not a distribution determined by discretizing the limiting buyer). A common positive change of unit maps every admissible bid and reserve bijectively, preserving the ordering of profits, least acceptance and opt-out. It multiplies every welfare, including the seller's retained value, by that unit. The $H$ used here is fixed at the unrestricted optimizer's high value in the units of top seller cost 1. The finite top seller cost is **not** fixed at 1.

In this scale [RATE §1](../RATE.md) gives $T_k\le R_0=10H/11$, and the high probability $p_k\ge1/121$. Thus the normalized probability buyer has the form $p_k(\delta_H+Q_k)$ with total low mass $b_k=1/p_k-1\le120$ in high-atom units. Its first best is $p_k B_k$, where
$$
 B_k=(1+b_k)\widehat m_k+\int\widehat E_k(v)\,dM_k(v)
 \quad\text{for the original seller }F_k .
$$
Hats here distinguish the original from the fill. The original normalized first best is at least $p_kH$, and $B_k\ge H$. No optimized buyer or inverse target is silently exchanged: one uses only the inequality that every deterministic reserve has loss at least $(1-\gamma_k)B_k$ against this fixed attaining pair in high-atom units. It holds also after averaging over the new comparison law, regardless of how that law was chosen.

Convergence $\gamma_k\to\Gamma$ follows by squeezing with the explicit staircase upper bound; the rough published $O(1/k)$ upper bound would already suffice. From **any** subsequence take a further weakly convergent subsequence of the two probability laws on the common compact domain. The benchmark converges by independence and continuity. For each fixed reserve, the simultaneous-motion adverse loss semicontinuity of [ATTAINMENT §§2–3](../ATTAINMENT.md) gives limiting loss at least $(1-\Gamma)$ times the limiting benchmark. The same subsequence works for every fixed reserve; no optimizing reserve sequence is taken. The limiting pair is therefore an unrestricted adverse minimizer. A continuous test separating $\{H\}$ from $[0,R_0]$ gives the limiting high mass and its uniform positive lower bound. The unique-pair [classification](../global/CLASSIFICATION.md) and [family uniqueness](../global/FAMILY.md) now remove even the free scaling, since the limiting high value is $H$. This argument for every subsequence proves full convergence, including $Q_k\Rightarrow Q$ after dividing by the high probability. Since $Q$ is atomless, its CDF convergence is uniform; no rate of marginal convergence or convergence of $T_k$ is required.

## 2. Fill, posts and endpoint conventions

For the filled CDF $G_k$, the suffix value is nonincreasing and $G_k$ is nondecreasing, by comparing a maximizing bid with a later cutoff. The slope bound is $1/(H-R_0)$ up to $R_0$, with $G_k=1$ thereafter. On $[\epsilon,R_0]$ the original CDFs converge uniformly by continuity of the limit; the suffix maximum is stable there, and the floor on $H-s$ is positive. At zero use the common Lipschitz estimate for the fills only. No assertion that $F_k(0)$ converges is used. The possible zero atom of $G_k$ is bounded below by $1/11$.

For any open reserve and $v\le H$, the filled buyer posts by nonincreasing high profit and the nonincreasing factor $(v-s)/(H-s)$ over the positive-profit range. For $v=H$ a flat tie is resolved at the reserve. The raw increasing prefix agrees with the clipped running prefix on its active range by [POSTING §1](../POSTING.md). The use of $g=\Gamma$, rather than $\gamma_k$, is essential. A violation $N_k(H)>1$ would give a finite adverse buyer strictly defeating the unrestricted guarantee by [CANONICAL §4](../CANONICAL.md). This is also why the modified posting seller in the activation argument satisfies $N^+(H)\le1$. The prefix identity yields, on the active range,
$$
 E_k(v)^2N'_k(v)=g\left(E_k(v)G_k(v)-\int_{\ell_k}^{v}G_k^2\right).
$$
Here $E_k,m_k$ refer to the fill. Its left-end value at $\ell_k$ is strictly positive and stays bounded away from zero, and the derivative of the right side is nonnegative a.e. This proves positivity, boundedness, uniform Lipschitz continuity and convergence of the active derivatives without convergence of the densities of the fills. Only the **right** derivative at activation is used.

## 3. Exact comparison and normalization in the residual

Use the probability made of $dN_k$ below $T_k$ plus the atom of mass $1-N_k(T_k)$ at $T_k$. At every low $v\le T_k$ (including $v=T_k$) the shutdown term is $(1-N_k(v))E_k(v)$: the atom at the reserve equal to the buyer's value causes shutdown and is not an open-reserve bid. At the high value the pad trades all ranks, giving exactly
$$
 \int(H-c)N_k(c)\,dG_k(c)=\lambda H-(1-N_k(H))E_k(H).
$$
For fictitious posting with the original seller, put $\phi=F_k-G_k$, $U(v)=\int_0^v\phi$. Then $\widehat E_k-E_k=U$ and $\widehat m_k-m_k=-U(H)$. In particular the difference of low benchmarks is $U(v)-U(H)$, and that of the high benchmark vanishes. Thus the low change in loss less $\lambda$ times the change in benchmark is
$$
 (g-N_k(v))U(v)+\lambda U(H)+\int_{(0,v]}(v-c)N_k(c)\,d\phi(c).
$$
The high contributes only its analogous Stieltjes integral. Summing the first two terms over the lows gives $\int\phi D_k$; the mean term is $\lambda b_k$, not $\lambda(1+b_k)$. Integration by parts of the remaining terms uses $w_k'=-(1+Y_k)$ a.e., $N_k(0)=0$, $\phi(R_0)=0$. No endpoint mass is lost, even if the original top is $R_0$. The product $w_kN_k$ is absolutely continuous, so no jump cross-term occurs. This gives $\int\phi J_k$.

Returning from posting to actual bids subtracts precisely the nonnegative cutoff correction $\mathcal R_k$: while open the true optimum accepts at least every rank posting would accept, and the endpoint ambiguities have no $dN_k$-mass. The pad cannot miss a rank on an open bid. Below activation, dropping the filled slack can only weaken this inequality. Combining with the fixed finite optimum's loss bound proves (2) with the stated signs. The signed integral tends to zero by boundedness of $J_k$ and convergence in area; hence $\mathcal R_k\to0$ before estimating any individual hole.

## 4. Geometry and the activation crossing

The complement of the contact set is relatively open, since $F_k$ is upper semicontinuous and $G_k$ continuous on $[0,H]$. Between successive atoms the suffix envelope is the larger of the current linear profit and a fixed future record. Holes are finite in number. In a hole the right endpoint is a contact and the high buyer's least optimal bid is that endpoint, including when another more distant bid ties. Contacts with a hole on each side cause no double count: original atoms are assigned to $(l,r]$, never $[l,r]$. A hole starting at zero eventually lies below activation, by vanishing mesh and $\ell>0$. The vanishing-mesh contradiction uses a fixed closed subinterval strictly inside any putative limiting hole of positive length. On that subinterval uniform positive fill slope forces strictly increasing limiting CDF, so it is in the active band $[a,1]$. A smaller interior interval has fixed positive limiting seller mass; high cutoffs are bounded by the left endpoint and the active prefix derivative is uniformly positive there. The high term of $\mathcal R_k$ alone cannot then vanish.

Holes **ending** at $\ell_k$ have $J_k=D_k\ge0$ a.e.; holes **starting** at $\ell_k$ admit all active-side estimates, with right derivative and inside lengths. An atom at the common endpoint can be assigned to the left cell only. Its nonnegative correction need not be used in the right cell. There is at most one hole crossing strictly. For that hole $l<\ell_k<r$, eventually $l$ is bounded away from zero, $r<a$ and both endpoints are contacts. Its integrated signed debit is bounded below by $-CL^2$ by the endpoint at $l$ and the fill Lipschitz bound.

Flattening $G_k$ to $G_k(r)$ on $[0,r)$ raises the mass at zero and leaves the part above $r$ unchanged. There is no new atom at $r$. The altered seller is admissible and still has nonincreasing high profit. With $u$ its mean reduction, $u\to0$ by flatness of the limiting CDF through $\ell<a$, and $u\ge l[G_k(r)-G_k(l)]\ge cL$. The altered activation weakly decreases because the gain function rises and the mean falls. For $v\ge\ell_k$, write $e=N^+-N_k$, $U=E^+-E_k$, and subtract the two **active** equations. The old-prefix integral removed from $(0,r]$ is uniformly $O(L^2)$: the old prefix is zero up to $\ell_k$ and thereafter at most $C L$ through $r$, while this part of the positive-price fill mass is $O(L)$. The changed atom at zero has coefficient zero. Since $0\le U(v)\le u$ and $N_k(v)\le1$,
$$
 (g-N_k(v))U(v)+\lambda u\ \ge\ \min\{\lambda,1-N_k(v)\}u\ \ge0 .
$$
The remaining integral operator is positive and, after division by $E^+$, has norm at most $10/11$. Before $\ell_k$ the difference is nonnegative. The negative part is consequently $O(L^2)$ globally. On any fixed positive-length closed interval strictly inside $(a,1)$, the forcing term is at least $c'u$, since $N_k$ converges uniformly there and $N<1$. Thus $e\ge c''u-O(L^2)$ there. Evaluating at $H$, the remaining positive kernel has mass bounded below on that same interval by weak convergence and $H>1$, giving $1-N_k(H)\ge e(H)\ge c'''L$. Finally $E_k(H)\ge H/11$; **only the crossing hole** consumes this slack. No global flattening of the finite optimizer or illicit use of its exact optimality after perturbation is needed.

## 5. Local estimates and uniformity

For active holes, $\bar f$ is bounded above and away from zero uniformly, and both endpoints are contacts. The original sum of masses on $(l,r]$ therefore equals the increase of the fill there. The mass-moment inequalities (3) hold, including the case of a single right-end atom. The high term uses $t_{H,k}(c_i)\le l$ and uniform Taylor estimates over the active part only; the $O(L^3)$ remainder follows from $\sum\delta_i=L,\ x_i\le L$. The low term needs no selected adjacent competitor. At any reserve missing $c_i$, the winning bid is below $c_i$ and weakly dominates buying at $c_i$. Bounding its acceptance by $F_k(c_i-)$, which is positive, and passing to the supremum gives (5). When the missed set is empty, the alternative $x_i$ suffices. The segment used lies **inside** $[l,c_i]$, even if the actual cutoff was below activation. Thus no derivative is taken across the activation kink. Replacing the low second moment at each $c_i$ by that at $l$ costs $O(LW)=O(L^3)$ since all low values are uniformly bounded and the total unnormalized low masses are bounded.

The weighted area is $\bar f J_k(l)(V-L^2/2)+o(1)L^2$. On the active side the CDFs of low buyers converge uniformly to an atomless law; hence both $Y_k$ and the tails weighted by $g-N_k$ have uniformly vanishing oscillation on intervals whose maximal length tends to zero. This follows by bounding increments by the bounded integrand times low mass on that interval. Together with active derivative convergence this controls $J_k$ without a per-hole estimate depending on the number of buyer or seller atoms. The inequality in (7) is thus uniform over arbitrary size ratios and numbers of skipped nodes.

## 6. Sign and summation

The limiting Grönwall bound follows from $(t-s)/(H-s)\le t/H$ for $0\le s\le t\le1<H$ and $E(t)\ge pt$. The exponent is $(H-a)\log(1/p)/H$, hence $w/(H-s)\le1/p<2$. Above 1 only the high atom contributes. The strict margin holds through the entire active interval, including any vanishing finite tails beyond the limiting seller support. Since $D_k\ge0$, the two endpoint slopes $d_l N'_k(l)$ and $J_k(l)/2+d_l N'_k(l)$ are uniformly positive. The difference between the bracket of (7) and $C_k(l)W$ is affine in $V$; its endpoint values are precisely the two positive multiples of $L^2-W$ stated in the manuscript. The error $o(1)L^2$ is absorbed using **both** lower bounds, on $W$ and on $L^2-W$, before summing. In particular this does not assume $W$ comparable to $L^2$.

Cauchy–Schwarz counts at most $k$ distinct original seller atoms, not the number of holes. The cell sum of the square roots is a Riemann approximation over the active holes only. The identity with the Stieltjes integral against the filled law uses $G_k'=G_k/(H-s)$ on holes and zero a.e. on their complement. No mass at zero occurs on $[\ell_k,R_0]$; crossing contributes $o(1)$ by its length. The moving endpoints are harmless because neither limiting endpoint is an atom. Thus the limiting integral is over $[a,1]$ with integrand $\sqrt{(F/d)C}=\sqrt{A/2}$ there. Together with $B_k\to B$ this yields exactly $(\int_a^1\sqrt A)^2/(2B)$, not twice or half that amount.

## Optional exact sharpenings, not required for validity

These can be used independently of the asymptotic estimates in §5. Set $d_l=H-l$ and $L=r-l$. On each active hole the fill has the exact form $G_k(l+x)=G_k(l)d_l/(d_l-x)$. Therefore
$$
 \bar f=\frac{G_k(l)}{d_l-L}=\frac{G_k(r)}{d_l},\qquad
 \sum_{j\le i}\delta_j\le x_i\frac{d_l-L}{d_l-x_i}\le x_i.
$$
In particular $V\ge(L^2+W)/2$ **exactly**. Also $F_k(c_i-)\le G_k(r)=\bar f d_l$, so (5) implies
$$
 c_i-t_{v,k}(c_i)\ \ge\ \frac{\delta_i(v-c_i)}{d_l}
 \quad (c_i<v\le H)
$$
without any relative $O(L)$ error, because $x_i\ge\delta_i$ and $v-c_i\le d_l$. These sharpenings leave the coefficient unchanged.

**Dependencies reviewed.** The pre-existing public files used above were read at repository commit c32b4c8ef01228d5f8d04402488be41a9de86fda; the upper proof and the candidate lower calculation were checked separately. The public global classification and its numerical existence/uniqueness certificate are prerequisites here, not re-certified in this audit.
