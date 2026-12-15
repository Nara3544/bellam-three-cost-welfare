# Attainment of the unrestricted bilateral-trade welfare guarantee

Bilateral buyer-offering with a reserve as in [Bellam, arXiv:2612.03036v2, §2](https://arxiv.org/html/2612.03036v2#S2). Both laws are independent, nonnegative, with finite first moments. The seller accepts at equality. The adverse buyer choice is an optimal price of smallest acceptance (opt-out whenever it is optimal). This result concerns true welfare, not a relaxed surrogate. It does not identify the minimizing distributions or improve any numerical bound.

Write \(\Gamma=\inf_{F,G}\sup_{R\ge0} W_R(F,G)/W^*(F,G)\), with \(W^*={\bf E}\max(C,V)>0\), and \(\beta=1-\Gamma\). Thus \(\beta\) is the supremum over the independent laws of the **infimum over deterministic reserves** of the normalized true adverse loss. The infimum \(\Gamma\) is attained under adverse ties. Every minimizing sequence normalized by \({\bf E}C_n+{\bf E}V_n=1\) has a subsequence converging in 1-Wasserstein distance in both marginals to a minimizing pair. In particular neither marginal loses a first moment to infinity along that subsequence. Attainment is not asserted for alternative ties; their global infima still agree.

## 1. Normalize and take weak limits

A common positive scaling of all costs, values and reserves leaves the ratio unchanged. Take a minimizing sequence normalized by \({\bf E}C_n+{\bf E}V_n=1\). Write \(F_n,G_n\) for its laws and \(D_n={\bf E}\max(C_n,V_n)\in[1/2,1]\). The first moment bound gives joint tightness of the two marginal sequences. Extract one subsequence with weak limits \(F,G\), \(D_n\to D\in[1/2,1]\), and marginal means converging individually to \(\bar m,\bar u\) with sum 1. The limiting \(C,V\) remain independent by taking the product law; their means \(m,u\) are finite and satisfy \(m\le\bar m,u\le\bar u\) by truncation. Along this subsequence \(D^*={\bf E}\max(C,V)\le D\) by weak product convergence and truncation.

An elementary two-cost/two-buyer instance has strictly positive worst loss, so \(\beta>0\). For instance take costs 0,1 equally likely and values 0.4,1.5 equally likely: for \(R\le 0.4\) high types strictly prefer a reserve bid earning at least 0.55 to bidding 1 for profit 0.5; otherwise low types shut out and have positive gains at stake. The limiting benchmark will be positive by the loss inequality below; we do not assume it while taking weak limits.

## 2. A bounded moving buyer value against a weakly moving seller

Fix one finite reserve \(R\), and let \(v_n\to v<\infty\). Denote first-best gains \(E_n(x)={\bf E}(x-C_n)^+\) and \(E(x)={\bf E}(x-C)^+\). For \(x_n\to x<\infty\), \(E_n(x_n)\to E(x)\): \(c\mapsto(x-c)^+\) is bounded and continuous on nonnegative costs, and each \(E_n\) is 1-Lipschitz.

Write \(\pi_n\) for optimal buyer profit at \((F_n,R,v_n)\) and \(\pi\) for that at \((F,R,v)\), always including opt-out. The inequality \(\liminf\pi_n\ge\pi\) is immediate if \(\pi=0\). If \(\pi>0\), take a limiting maximizing bid \(p\in[R,v)\), which exists because \(q\mapsto(v-q)F(q)\) is upper semicontinuous on \([R,v]\). Approximate \(p\) by continuity prices \(q\downarrow p\) of \(F\) with \(p<q<v\); these are still feasible. For each such fixed \(q\), \(F_n(q)\to F(q)\), and for large \(n\) it remains below \(v_n\). Hence \(\liminf_n\pi_n\ge(v-q)F(q)\); let \(q\downarrow p\) and use right continuity. This handles an atom or a reserve at the limiting optimal price without assuming \(F_n(p)\to F(p)\).

Denote achieved true gains by \(A_n\) and limiting adverse gains by \(A\). We prove \(\liminf A_n\ge A\). For \(\pi=0\) the limiting adverse gain is zero and all \(A_n\ge0\). Otherwise choose a subsequence attaining the liminf, with positive profits bounded away from zero eventually. Every chosen profit-maximizing price \(p_n\) is then in \([R,v_n)\); along a further subsequence let \(p_n\to p_*\) and \(F_n(p_n)\to s\in[0,1]\). By weak convergence \(s\le F(p_*)\): for any continuity point \(q>p_*\), \(F_n(p_n)\le F_n(q)\) eventually, and then let \(q\downarrow p_*\). Now
\[
 \pi\le (v-p_*)s\le(v-p_*)F(p_*)\le\pi .
\]
The first inequality uses the profit liminf, the second \(p_*\le v\), and the third \(p_*\ge R\). All are equalities; positive \(\pi\) yields \(p_*<v\), \(s=F(p_*)\), and \(p_*\) is an actual maximizing bid. Regardless of ties in the approximation, \(A_n=(v_n-p_n)F_n(p_n)+E_n(p_n)\) on this subsequence, and its limit \(\pi+E(p_*)\) is the achieved gain of that limiting maximizing bid, at least the adverse achieved gain \(A\). If \(R=v\), the limit profit is zero and the former branch applies, including buyers approaching from above. Thus at this arbitrary fixed \(R\)
\[
 \limsup_n L_{F_n}(R,v_n)\le L_F(R,v).
\tag{1}
\]
The same argument with \(F_n=F\) proves upper semicontinuity in \(v\); or use the preceding canonical result. Loss is a nonnegative measurable function bounded by \(E(v)\le v\). No regularity in reserve \(R\) is asserted.

## 3. Escaping buyers carry uniformly negligible lost welfare

The mean normalization bounds \(1-F_n(H)\le1/H\) for every \(H>0\), uniformly in \(n\). Fix \(H\ge R\) and \(M>H\). If \(v>M\), the buyer can bid \(H\), so actual gain is at least \((v-H)F_n(H)\). Consequently
\[
 0\le L_{F_n}(R,v)\le H+v/H,\qquad
 \int_{v>M} L_{F_n}(R,v)\,dG_n(v)\le H/M+1/H.
\tag{2}
\]
Only first-moment boundedness is used, not uniform integrability. The identical estimate holds for the weak limits because their marginal means are at most 1. Since \(H\) may first be taken large and \(M\) larger, this is the uniform integrability of **loss**, excluding an unjustified analogous assertion for benchmark or raw gains.

For an explicit integration of (1), take a common uniform \(U\in(0,1)\) and couple buyers by their generalized inverses \(V_n=G_n^{-1}(U), V=G^{-1}(U)\). Weak convergence on the real line implies \(V_n\to V\) almost surely (the quantile's continuity points have full Lebesgue measure). This coupling changes no expectations and does not change independence of each model's marginals. For each \(M>0\), \(\min(L_{F_n}(R,V_n),M)\) is bounded by \(M\), so reverse Fatou and (1) give
\[
 \limsup_n {\bf E}\min(L_{F_n}(R,V_n),M)\le
          {\bf E}\min(L_F(R,V),M).
\]
On \(V_n\le M\) truncation does nothing because \(L\le V_n\); otherwise its error is bounded by (2). Let \(M\to\infty\), with fixed \(H\ge R\), and then \(H\to\infty\). This gives \({\bf E}_G L_F(R,V)\ge \limsup_n {\bf E}_{G_n}L_{F_n}(R,V_n)\) for every finite \(R\). The common subsequence was selected *before* fixing \(R\).

## 4. Attainment and no escaped first moment

Put \(\beta_n=\inf_R {\bf E}_{G_n}L_{F_n}(R,V_n)/D_n\to\beta\). For every finite \(R\), the preceding bound implies
\[
 {\bf E}_G L_F(R,V)\ge \beta D.
\]
Since \({\bf E}_G L_F(R,V)\le D^*\), this proves \(D^*\ge\beta D>0\), including full exclusion of the all-zero limit. Hence the limiting pair is admissible and
\[
 \beta\ge \inf_R {\bf E}_G L_F(R,V)/D^*
          \ge \beta D/D^*\ge\beta .
\]
The first inequality is the definition of the global supremum and the last uses \(D^*\le D\). Therefore \(D^*=D\) and the ratio attains \(\Gamma\).

For the stronger first-moment claim, use the identity
\(\max(C,V)=C+V-\min(C,V)\). In each original pair and the limit, independence gives
\(\Pr(\min(C_n,V_n)>t)=\Pr(C_n>t)\Pr(V_n>t)\le 1/t^2\) for \(t>0\).
Thus the integrated tail beyond \(M\ge1\) is at most \(1/M\), and bounded truncations of the continuous minimum converge under weak product convergence. It follows that \({\bf E}\min(C_n,V_n)\to{\bf E}\min(C,V)\). Consequently
\[
 D=1-{\bf E}\min(C,V),\qquad
 D^*=m+u-{\bf E}\min(C,V).
\]
Equality \(D^*=D\) gives \(m+u=1\). Individual lower semicontinuity and \(\bar m+\bar u=1\) imply \(m=\bar m,u=\bar u\). Weak convergence plus first-moment convergence is precisely convergence in 1-Wasserstein distance on the nonnegative real line. The same extraction applies starting with any subsequence of any normalized minimizing sequence.

A zero seller mean cannot occur at an optimum, since then costs vanish almost surely and reserve zero is efficient on every value. A zero buyer mean would likewise yield first best at any reserve. Since \(\beta>0\), both limiting means are positive. A degenerate (deterministic) seller is likewise excluded by placing the reserve at its sole cost.

## 5. Tie scope

For adverse ties the upper semicontinuity proof uses precisely the minimum-gain maximizing action. It does not transfer automatically to any fixed favorable tie convention. The *infimum ratio* nevertheless agrees across all measurable conventions. For a fixed seller and \(v'<v\), any optimizer at \(v'\) has acceptance no greater than every optimizer at \(v\), by the two affine optimality inequalities (including opt-out). The lower-value buyer's true loss under any rule is at least \(L_F(R,v)-(v-v')\) uniformly in \(R\), since trade sets are nested prefixes and the old missed gains drop by at most \(v-v'\). For \(v'=(v-\epsilon)^+\) the equality case \(v'=v=0\) is harmless. Lowering every buyer value this way preserves positive denominator for small \(\epsilon\), cannot increase it, and leaves the new aggregate loss under any rule at least the old adverse loss minus \(\epsilon\). A strict threshold below \(\beta\) is therefore approached under every rule. Whether these infima are attained under other rules is a different question.

## Review scope

This result concerns existence and compactness only. It does not identify the extremizing laws and does not change the separate [0.787 lower-bound certificate](REVIEW.md). The proof is self-contained apart from standard weak-convergence facts; no numerical solver or code is needed.
