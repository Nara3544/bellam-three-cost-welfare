# Eventual exact diagonal value and exponential buyer support

**Claim.** There exists an integer $k_*$ such that for every $k\ge k_*$ the conclusions below hold. The threshold is not effective. These statements concern the adverse true-welfare model in [the eventual staircase theorem](THEOREM.md). Only the infimum and support-cap conclusions are asserted for arbitrary well-defined buyer tie rules, not uniqueness or attainment.

1. The sharp guarantee equals the **attained minimum** of the explicit diagonal threshold-tree family below, a rational objective with $k$ scalar parameters.
2. For each fixed attaining seller there is a unique adverse worst buyer law, with exactly $1+2^{k-2}$ distinct values.
3. The minimum buyer support cap giving the unrestricted infimum, with at most $k$ seller costs, is exactly $1+2^{k-2}$. Every smaller cap gives a strictly greater guarantee.

## 1. The rational minimization

Let $m=k-1$ and $a_1,\ldots,a_m,x\in(0,1)$. Write
$$
 P_i=\prod_{j\le i}(1-a_j),\quad P_0=1,\quad q=P_m,\quad
 c_0=0,\quad c_i=1-P_i x,\quad f_0=q,\quad f_i=q a_i/P_i .
$$
With mean $M$ and $E(v)=\sum_i f_i(v-c_i)^+$, start a tree with value $1$, weight $1$. Every node $v$ of weight $w_v$ sends to each $0<c_i<v$ a child
$$
 t_i(v)=c_i-\frac{a_i}{1-a_i}(v-c_i),\qquad
 w_{t_i(v)}=\frac{w_v f_i(v-c_i)}{E(t_i(v))}.
$$
For $v\le1$, high profits at positive nodes equal $qx$ and at lower values become $qx-(1-v)F_i$, nonincreasing in rank. The zero node weakly beats every positive node before restrictions. The missed-cost cutoff is exactly $t_i(v)$ with adverse endpoint inclusion, by [the uniqueness lemma §2](UNIQUE-BUYER.md); the proof of the cutoff uses only this profit order. First children have values $1-x,c_1,\ldots,c_{m-1}$. All later children land strictly inside their respective steps, and all children are at least $1-x>0$. Thus the tree is finite, all denominators are positive, and the rank of each descendant is fixed across this open cube, so its objective is rational.

Normalize these weights to an independent buyer. For each edge the parent's weighted missed gain at reserves up through the child cutoff is the child's weighted shutdown loss at and above that cutoff. At the cutoff both occur. At $R\ge v$ the parent is shut down and that edge still has the child shutdown. Pairing each nonroot shutdown with its incoming gain therefore shows that the loss at every reserve is at least the sum of all child weighted shutdown amounts, with equality at reserve 0. The root's own shutdown only increases loss. Define
$$
 L=\sum_{v\ne1}w_v E(v)>0,\qquad B=1+M\sum_{v\ne1}w_v .
$$
The unnormalized first best is $B+L$ and the optimal welfare ratio is $B/(B+L)$. Thus for every k in this construction $\gamma_k\le\inf B/(B+L)$.

## 2. Every attaining seller and every tight high type

Use [ADJACENT §§1–2](../ADJACENT.md) to select an attaining seller with exactly $k$ costs. Its smallest cost is zero by the translation argument of [CONTACT §1](CONTACT.md). There is at least one tight high type. Further, **any** tight high type $h$ above this seller's top can be made an atom of a finite one-high attaining buyer as proved in [the uniqueness lemma §1](UNIQUE-BUYER.md), via the finite cancellation measures at equality. These are exactly among the choices permitted by ADJACENT §2. The quantifiers in [the eventual staircase theorem](THEOREM.md) therefore give, simultaneously for every such seller and tight high $h$, for all sufficiently large $k$,
$$
 (h-c_i)F_i=h-T \quad(1\le i\le m),\qquad hF_0>h-T .
$$
This is the first hypothesis of the uniqueness lemma. Only one tight high value is then possible since $F_2>F_1$.

Scale such a tight high to the fixed limiting horizon $H$ used in the staircase theorem. For any sequence of attaining choices as $k\to\infty$, the seller CDFs converge uniformly to the continuous extremizer's CDF on $[0,H]$, and all are contact sellers for large k, with an atom at zero and on the common support bound. Apply [CONTACT §2](CONTACT.md) with comparison seller **equal to the original seller** at target $\gamma_k$. It yields $\ell_k\to\ell$ for the activation of the canonical prefix, and a uniformly strictly positive a.e. derivative above activation for large $k$, with an absolutely continuous raw prefix there agreeing with the canonical one. The finite witness prefix through the seller top is the restriction of this canonical prefix. The staircase theorem gives $a_k=H-(H-T)/F_0\to a>\ell$. Consequently $\ell_k<a_k$ and the canonical prefix strictly increases through $c_{m-1}$ for all sufficiently large $k$. This conclusion is uniform over the attaining choices: any unbounded sequence of exceptions would violate the sequence argument just given. This proves the second hypothesis, without assigning a numerical threshold.

## 3. Conclusions

By [the uniqueness lemma](UNIQUE-BUYER.md) the attaining adverse buyer conditional on each such seller is the unique normalized tree, with exactly $1+2^{k-2}$ distinct values. Rescale the tight high to $1$. Take $a_i=f_i/F_i$, so $P_i=F_0/F_i$, and $x=(1-T)/F_0$ in these normalized units. The initial strict profit drop and $T<1$ give $0<x<1$. The staircase identity then yields exactly $c_i=1-P_i x$, matching §1. Since an attaining pair exists, the corresponding point of the **open** cube attains $\gamma_k$. Hence
$$
 \gamma_k=\min_{(a_1,\ldots,a_m,x)\in(0,1)^k}\frac{B}{B+L}
$$
for all sufficiently large $k$. The [support-cap lemma](SHARP-BUYER-SUPPORT.md) gives conclusion 3, including transfer to other tie conventions; equality of the unrestricted infima follows as well. Neither uniqueness of the minimizing parameters nor a closed form for their optimizer is needed or asserted. $\square$
