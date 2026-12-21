# Strict ordering of the two highest hazards in the activated diagonal family

**Status.** Exact analytic consequence of an existing slope theorem. Neither a new general ordering theorem for all hazards nor a full finite-support welfare bound. The separate replay checks the identities and signs at rational inputs; it is not the proof.

Let $m=k-1\ge2$ and use the equal-profit staircase coordinates in `continuous/rate/LAST-SPLIT.md`: positive hazards $a_1,\ldots,a_m$ in $(0,1)$, $r>0$, $p_i=\sum_{j\le i}a_j$ and $P_i=\prod_{j\le i}(1-a_j)$. Put $A=p_m$, $q=P_m$,
$$
c=(1+r)/q,\qquad d=(1+r)(1/q-1)-A,\qquad
F_K=c+dH-KG.
$$
Here $G>0$, $H>0$ are the exact normalized tree sums; the tree's own odds equal $(c+dH)/G$. A comparison $K$ is activated when $D=d/K\le r$. For an open hazard vector $d>0$, e.g., $1/q=\prod_j(1-a_j)^{-1}>1+A$. The proof uses $0<K\le91/20$ so that the checked [UNIFORM](../../wave3/teamB_localization/UNIFORM.md) slope theorem applies.

**Result.** Let $u=a_{m-1}$, $v=a_m$.

1. If $u>v$ then transposing $u,v$ decreases $F_K$ strictly at any such comparison $K$, and in particular strictly lowers the own odds if $K$ is the original tree's own odds.
2. If $u=v=a$, the antisymmetric directional derivative $\partial_{a_{m-1}}F_K-\partial_{a_m}F_K$ is strictly positive. The corresponding own-odds derivative is strictly positive if evaluated at the original tree's own odds.
3. Consequently any interior diagonal minimizer in the stated odds range has $a_{m-1}<a_m$. In particular this holds for every minimizing diagonal with $k\ge8$ using interior attainment and activation (PREFIX_REDUCTION §1) and the rational eight-cost witness followed by monotonicity in $k$. The result does not assume the originally unknown stationary point is unique.

## 1. Collapse the two root branches to one prefix

With $D$ frozen, let $n_i(t)$ be the raw coefficient of LAST-SPLIT (2), where $i=m-2$: this depends only on the first $i$ hazards, $D,r$ and $t$. The physical domain of the step with this prefix in the given vector is $0\le t\le u$, including both endpoints. The general tree identity LAST-SPLIT (5) is
$$
S_K:=G-DH=\sum_{j=1}^m a_j n_{j-1}(0).
$$
The last summand here, after isolating its coefficient $v$, is $n_{i+1}(0)=n_i(u)$: at the common endpoint the newly included $u$ term has zero edge gain. Concretely the two denominators are both $r+p_i+u$, and at every earlier rank $j\le i$ the transferred argument $s_j=a_j(P_i/P_j)(1-u)$ is unchanged. Hence with $R_i=\sum_{j=1}^i a_j n_{j-1}(0)$,
$$
S_K=R_i+u n_i(0)+v n_i(u).\tag{1}
$$
There are no higher slots whose subtrees have to be compared. In general one cannot use (1) for a nonterminal pair.

## 2. Use strict concavity on one physical interval

The swap leaves $q,A,r$, and thus $c,d,D$, invariant. In the permutation placing $\max(u,v)$ penultimate, every $t\in[0,\max(u,v)]$ is in the same physical step for the same common prefix. Both vectors are activated at $K$. UNIFORM and [ENDPOINT](../../wave3/teamB_localization/ENDPOINT.md) imply that $n_i$ has strictly positive slope and is strictly concave on its step interior, with a smooth rational extension to the two endpoints from within the step.

For clarity this concavity can also be checked directly in these coordinates. Put $Q=r+p_i+t$, $C=Qn_i$, $h_j=a_jP_i/P_j>0$, $g_j=a_j-(1-t)h_j\ge0$, $s_j=(1-t)h_j$. Induct on the prefix rank. The base $n_0(t)=1-D/(r+t)$ is strictly concave since $D>0$. For $0<t<\max(u,v)$ every child argument is strictly inside its earlier physical step, $0<s_j<a_j$. From LAST-SPLIT (2),
$$
C''=\sum_{j\le i}h_j^2[-2 n_{j-1}'(s_j)+g_j n_{j-1}''(s_j)],
\qquad n_i''=(C''-2 n_i')/Q.
$$
Prior child slopes are positive, child curvatures are negative, and the current slope is positive by UNIFORM. Thus the right side is strictly negative.

For $u>v$, subtract (1) before and after transposition:
$$
S_{K,\mathrm{swap}}-S_K=
uv\left[\frac{n_i(v)-n_i(0)}v-\frac{n_i(u)-n_i(0)}u\right]>0.
$$
The strict inequality is strict decrease of secant slopes of a strictly concave function. It implies $F_{K,\mathrm{swap}}<F_K$, since $F_K=c-K S_K$. If $K=(c+dH)/G$ initially then $F_K=0$ initially and therefore the swapped vector has own odds $K+F_{K,\mathrm{swap}}/G_{\mathrm{swap}}<K$. No activation at the swapped vector's lower own odds is required for this identity.

At $u=v=a$, the infinitesimal perturbation $(a+\varepsilon,a-\varepsilon)$ has $A'=q'=0$, so $c'=d'=D'=0$ at $\varepsilon=0$. At fixed $K$ the derivative of (1) is
$$
\frac{dS_K}{d\varepsilon}
=n_i(0)-n_i(a)+a n_i'(a)<0.
$$
Strict concavity gives the final inequality by integrating $n_i'(t)>n_i'(a)$ on $0<t<a$; the derivative at $a$ is the affine-segment formula's derivative from the left, equal to the smooth $n_i(t)$ formula's derivative at $a$. Consequently $F_K'>0$. At original own odds $K$, the derivative of own odds is $F_K'/G>0$ because $F_K=0$ there. The opposite perturbation improves the objective and remains in the open parameter cube. This excludes equality at a minimum independently of whether any numerical mesh approaches the equality case.

## Scope and verification

The theorem signs only the combined residual (rather than $G$ and $H$ separately). It is distinct from the existing LAST_SIGN and TERMINAL_TWO results on **profits**. The result can equally be used at larger fixed comparison $K$ when strict raw monotonicity on both permutations has an independent proof, such as the separate $K\le249/50$ certificate for up to eight costs. It assumes no optimality of a permutation within arbitrary seller distributions; optimizers outside the equal-profit staircase are not covered.

Run `python3 -B verify_last_pair_order.py`. The test independently expands the whole tree and compares it to the recursive scores in (1), evaluates both sides of the transposition formula and the own-odds identity, and uses exact Fraction dual numbers for the tie derivative, including derivatives of both $q$ and $d$. Observed: 80 fixed-comparison swaps; 80 exact tie derivatives; 4 activated own-odds swaps. The analytic proof's only computational dependency is the existing exact UNIFORM slope theorem.
