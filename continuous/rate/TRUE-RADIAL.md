# Exact one-dimensional reduction of the true staircase family at any finite support

This is an analytic **family** theorem. Unlike the radial result for the forced majorant, the objective here is the **true** threshold-tree ratio $B/(B+L)$, with adverse ties. No assertion is made that unrestricted profiles are staircases for all finite support sizes, or that the remaining hazard minimizer is unique. Assume $m\ge1$ positive nodes, zero cost at the bottom, and a fixed hazard vector $a\in(0,1)^m$.

## Statement

Use the normalized high value 1, $P_0=1$, $P_i=\prod_{j\le i}(1-a_j)$, $q=P_m$, $A=\sum_{j=1}^m a_j$. The seller charges $c_i=1-P_i x$ with masses $f_i=q a_i/P_i$, $c_0=0$, $f_0=q$, and common positive profit parameter $0<x<1$. Take the independent threshold-tree buyer defined below. There is exactly **one** minimizing $x$ at these fixed hazards. The function $x\mapsto B/(B+L)$ is strictly decreasing before that point, strictly increasing afterwards, with **strictly positive second derivative** at its minimum. For rational hazards the minimizer is a real algebraic number specified by an explicit polynomial and unique-root interval. The result is uniform over the number of steps and does not require interval search over the hazard domain.

## 1. The model, the tree, and the initial reserve gap

A nonnegative deterministic reserve $R$ is chosen for the instance. Given value $v$, the buyer may opt out or bid $p\ge R$ to maximize $(v-p)\Pr(C\le p)$. The seller accepts at equality; the buyer takes the least acceptance among maximizers, opting out at zero maximum profit. Welfare is the value upon trade and the seller cost otherwise. Define $E(v)=\sum_{i=0}^m f_i(v-c_i)^+$ and $M=\sum_{i=0}^m f_i c_i$, so first best conditional on $v$ is $M+E(v)$.

Start with the root $(u,w_u)=(1,1)$. For each node and each positive cost $c_i<u$, attach a child
$$
 v=c_i-\frac{a_i}{1-a_i}(u-c_i),\qquad
 w_v=\frac{w_u f_i(u-c_i)}{E(v)} .
$$
The buyer law is the normalized set of all tree weights, independent of the seller. Below we prove that the tree is finite, and all values and weights are positive. Put
$$
 L=\sum_{v\ne1}w_v E(v),\qquad B=1+M\sum_{v\ne1}w_v.
$$
Then the best-reserve welfare ratio for **this actual law** is $B/(B+L)$. Indeed positive-cost bid profits at type $u\le1$ have the form $qx-(1-u)F_i$, with $F_i=q/P_i$, so are nonincreasing. The zero-cost bid at reserve zero strictly beats them, because its profit is $qu$ and $x<1$. For $R<u$, the cutoff for missing positive cost $c_i<u$ is exactly its child $v$ above. On $[c_{i-1},c_i)$ compare $(u-R)F_{i-1}$ with $(u-c_i)F_i$; earlier reserves allow at least the previous node, and reserves at or above $c_i$ trade that cost whenever they are below $u$. At the cutoff ties select the lower acceptance. Below the cutoff, the parent's missed gain on $c_i$, times its weight, equals $w_v E(v)$; from the cutoff onward, the child's shutdown contributes that same quantity. The two contributions may both occur at a tie. Every parent's shutdown and its missed-cost losses are disjoint events since the latter require $R<u$. Therefore the total raw loss is at least $L$ at every reserve, and exactly $L$ at zero. The unnormalized benchmark is $1+\sum_{v\ne1}w_v(M+E(v))=B+L$, giving the assertion.

### 1.1 Reparameterization

Set
$$
 r=\frac{1-x}{x}>0,\qquad
 d_0=1/q-1-A>0,\qquad d_1=1/q-1>0.
$$
The seller mean is $M=1-q(1+Ax)=q(d_0+d_1 r)/(1+r)$. Every nonroot node $v$ is of the form $v=1-h_v x$ with $0<h_v\le1$ independent of $x$. In fact the root has $h=0$, and for a parent $v=1-h_v x$ cost $c_i$ generates a child exactly when $h_v<P_i$. Its coordinate is
$$
 h_{v'}=P_{i-1}-a_i h_v/(1-a_i).
$$
The bounds $P_i<h_{v'}\le P_{i-1}$ yield $c_{i-1}\le v'<c_i$ for $i>1$ and $0<v'<c_1$ for $i=1$. In particular each successive generation decreases in value and the tree terminates. Define
$$
 E(v)=\sum_{j=0}^m f_j(v-c_j)^+,\qquad
 b_v=1-h_v+\sum_{j=1}^m a_j(1-h_v/P_j)^+.
$$
Then $b_v\ge0$ is independent of $r$ and
$$
 E(v)=\frac{q}{1+r}(r+b_v).
$$
The first root child has $h_v=1$, $b_v=0$. Every other root child has $h_v<1$ and $b_v>0$. For each edge from $u$ to $v$, define
$$
 g_{uv}=a_i(1-h_u/P_i)>0,
$$
where $i$ is its generating cost. The tree weighting rule yields
$$
 w_{\mathrm{root}}=1,\qquad
 w_v=w_u\,g_{uv}/(r+b_v).
$$
Indeed $f_i(u-c_i)=q g_{uv}/(1+r)$. These formulas are exact on the open half-line; they do not continue the trading rule into unphysical values.

## 2. The loss contacts and pole order

For a nonroot node $v$ let
$$
 W_v(r)=\frac{\prod_{\text{edges on the path to }v} g_{uw}}
                  {\prod_{\text{nonroot ancestors }u\text{ of }v}(r+b_u)}.
$$
Exclude $v$ from its own ancestors. Thus $W_v=w_v(r+b_v)$, and
$$
 \frac{1+r}{q}L=\sum_v W_v,\qquad
 \frac{1+r}{q}B=\frac{1+r}{q}+(d_0+d_1r)\sum_v\frac{W_v}{r+b_v}.
$$
The sums here and below range over nonroot nodes. Put $G=\sum_v W_v$, $H=\sum_v W_v/(r+b_v)$. Since $E(v)$ is strictly increasing along the value axis, $b_u>b_v$ for every parent-child pair. Hence
$$
 G>0,\quad H>0,\quad G'\le0,\quad H'<0,\quad
 \frac{B}{L}=\frac{(1+r)/q+(d_0+d_1r)H}{G}.                  \tag{1}
$$

For a nonroot subtree viewed from coordinate $b=b_u$, the outgoing gains add to
$$
 l(b)=\sum_{u\to v}g_{uv}=b-1+h_u.
$$
Let $p_i=\sum_{j\le i}a_j$, $p_0=0$; consider $0\le b\le p_{m-1}$. A type of coordinate $b\in[p_i,p_{i+1}]$ has $h_u=P_i(1+p_i-b)$ and
$$
 l(b)=b-1+P_i(1+p_i-b),\qquad l'(b)=1-P_i .
$$
In this interval the edge of rank $j\le i$ has
$$
 g_j(b)=a_j[1-(P_i/P_j)(1+p_i-b)],\qquad b_j(b)=p_j-g_j(b).
$$
In particular $g_j(p_j)=0$, $0\le g_j'(b)=a_jP_i/P_j\le a_j$ for $b>p_j$, and $b-b_j(b)=b-p_j+g_j(b)>0$ on live edges. All of this follows either by substituting the formula for $h$ or by using the CDF slopes. The notation $b_j(b)$ denotes a **child** coordinate, not a pole index.

For an external parameter $B_0\ge b$, define the finite signed subtree transforms
$$
 h(b;B_0)=1-\sum_{p_j<b}\frac{g_j(b)}{B_0-b_j(b)}h(b_j(b);B_0),\quad
 t(b;B_0)=l(b)-\sum_{p_j<b}\frac{g_j(b)}{B_0-b_j(b)}t(b_j(b);B_0).       \tag{2}
$$
Here $h(\cdot;\cdot)$ is a new signed transform, not the price coefficient $h_u$. These formulas are finite by descending child rank, and every displayed denominator is strictly positive on its summation range. They arise by expanding the residues of $H,G$ at the pole $r=-B_0$. Specifically, a pole indexed by $u$ with $b_u=B_0$ contributes
$$
 \operatorname{res}_{-B_0} H\big|_u=W_u(-B_0)h(B_0;B_0),\qquad
 \operatorname{res}_{-B_0} G\big|_u=W_u(-B_0)t(B_0;B_0).               \tag{3}
$$
Indeed $H=\sum w_u$ and $G=A+\sum w_u l(b_u)$ by grouping child edges. Below $u$ each new weight contributes the signed factor $-g_j(b)/(B_0-b_j(b))$. The ancestors in $W_u(-B_0)$ have larger coordinates, so its sign is positive. Even if equal poles occurred on different branches, their contributions would add; no path has a repeated pole. The root child at zero is a leaf, proving that $H$ has a positive pole at zero while $G$ extends there with finite positive value.


## 3. A monotone residue ratio

All nonroot poles lie in $[0,p_{m-1}]$, since the largest root child has $b=p_{m-1}$ and every subsequent child has smaller $b$. For $0\le b\le p\le p_{m-1}$ put
$$
 w_j(b;p)=g_j(b)/(p-b_j(b)),\qquad
 \nu(p)=t(p;p)/h(p;p).
$$
The letter $p$ stands for the external pole parameter $B_0$ of (2), not a bid. On an active edge $p_j<b$,
$$
 0<w_j\le a_j/(1+a_j)<1/2 ,
$$
since $g_j(b)\le a_j(b-p_j)\le a_j(p-p_j)$. We show that $h(p;p)>0$, that $\nu$ is nonnegative and continuous on the whole interval, and that $\nu$ is nondecreasing **up to pole 1**. The latter is all the sign argument will need.

### 3.1 A secant equation

Fix $p$ between two successive breakpoints, so $p_I<p<p_{I+1}$ for some $I\le m-2$; on $0<p<p_1$ use $I=0$. Let $v,c$ be scalars with $v h(p;p)-c t(p;p)=0$. Define
$$
 U(b)=v h(b;p)-c t(b;p),\qquad
 Q(b)=U(b)/(p-b)\quad (b<p),\qquad
 \varphi(b)=c l(b)+\sum_{p_j<b} g_j(b)Q(b_j(b)).
$$
By (2), $U=v-\varphi$ and $U(p)=0$, so
$$
 v=\varphi(p),\qquad Q(b)=\frac{\varphi(p)-\varphi(b)}{p-b}.       \tag{4}
$$
Between breakpoints all these functions are differentiable: descendants lie strictly inside their preceding step, with strictly smaller coordinate, and the depth is finite. At an internal breakpoint the entering term vanishes because $p$ is strictly larger than that breakpoint. Thus $\varphi$ is continuous, piecewise smooth with bounded derivative up to either side of a step, and $Q$ extends to $p$ by a one-sided limit.

At an interior point $b$ of step $i$, differentiation of (4), using $b_j'=-g_j'$ and $Q'(b)=[Q(b)-\varphi'(b)]/(p-b)$, gives
$$
 \varphi'(b)=\sum_{j\le i} g_j'(b)
      [c+(1-w_j)Q(b_j)+w_j\varphi'(b_j)] .                     \tag{5}
$$
The coefficients $g_j'=a_j P_i/P_j$ sum to $1-P_i<1$. The secant $Q$ lies between the infimum and supremum of $\varphi'$ over the entire interval. 
First suppose $h(p;p)=0$. Choose $v=1,c=0$, and let $M_*$ denote the supremum of $|\varphi'|$. All secants have absolute value at most $M_*$, so (5) gives $M_*\le(1-P_I)M_*$, hence $M_*=0$. Since $\varphi(0)=0$, this contradicts $\varphi(p)=v=1$. The same argument applies at a breakpoint $p=p_j$ using the left interval and omitting the zero-gain edge; at $p=0$ the value $h(0;0)=1$ is immediate. Thus the denominator transform has **no zero**, even when the hazards sum to more than one.

Now take $v=\nu(p)$ and $c=1$. A negative infimum $L$ is impossible: each right side would be at least $(1-P_i)(1+L)$, uniformly strictly larger than $L$ among the finitely many steps. Using the supremum on the right then gives
$$
        0\le \varphi',Q\le C:=(1-P_I)/P_I .                     \tag{6}
$$

In particular, $v=\varphi(p)\ge\varphi(0)=0$ for all poles including the left limits at breakpoints.

### 3.2 A derivative that controls the change in pole below one

For this subsection only, let $p\le1$ and suppose $p$ is strictly inside a step. Then $\sum_{p_j<b} w_j<1$ for each $b\le p$ because $\sum_{p_j<b}a_j\le p\le1$. Thus $0<h(b;p)\le1$ by (2) and descending-rank induction.

Put $W(b)=\sum_{p_j<b}w_j Q(b_j)$. Each summand is nondecreasing, since
$$
 \frac{d}{db}[w_jQ(b_j)]
   =\frac{g_j'}{p-b_j}\big[(1-2w_j)Q(b_j)+w_j\varphi'(b_j)\big]\ge0 .
$$
It starts continuously at zero. On the final step near $p$, using (5) and dropping nonnegative terms gives
$$
 \varphi'(p)-W(p)\ge
 1-P_I-\sum_{j\le I}[w_j-(1-w_j)g_j']Q(b_j)
 \ge 1-P_I-C[p_I-(1-P_I)]\ge0.                                \tag{7}
$$
Here $w_j-(1-w_j)g_j'=[g_j-(p-p_j)g_j']/(p-b_j)\le a_j-g_j'$ because $g_j\le a_j(p-p_j)$ and $a_j\ge g_j'$. The last inequality is $(1-P_I)(1-p_I)/P_I\ge0$.

Differentiate $U(b)=v h(b;p)-t(b;p)$ with respect to the **external** parameter $p$ at fixed $b,v$, and denote that partial derivative by $D(b)$. From (2),
$$
 D(b)=W(b)-\sum_{p_j<b}w_j D(b_j).
$$
It follows that $0\le D(b)\le W(b)$ by descending-rank induction: $0\le D(b_j)\le W(b_j)\le W(b)$ and $\sum w_j<1$. The definition $U(p)=0$ along $v=\nu(p)$ now implies
$$
 h(p;p)\nu'(p)=\varphi'(p)-D(p)\ge0.                              \tag{8}
$$
The partials at $b=p$ are legitimate because the finitely many active denominators at that point are positive and the active edges do not change for sufficiently small variations within the current step.

### 3.3 Breakpoints

At a breakpoint $p=p_j$, the entering edge is absent; all older active edges have positive denominators and the ratio $\nu$ agrees with its left limit. For $p=p_j+\epsilon$, the new edge has $g_j=a_j\epsilon$ and $w_j=a_j/(1+a_j)$, with child coordinate $p_j-a_j\epsilon$. The older terms converge to the old sums in (2). The entering child's two transforms converge to $h(p_j;p_j),t(p_j;p_j)$ since all its active denominators stay positive. Thus the two right limits are their old values times $1/(1+a_j)$, leaving the ratio unchanged. This proves continuity of $\nu$. It also proves positivity of $h(p;p)$: the initial value is one, there are no zeros inside or at the endpoints of any step by §3.1, and each jump to the right multiplies the limiting value by a positive factor. By (8) the ratio is nondecreasing on $[0,\min(1,p_{m-1})]$ and by §3.1 it is nonnegative everywhere. The single-pole case $m=1$ needs only $h(0;0)=1,\ \nu(0)=0$.

## 4. The level crossing and a unique minimizer

Let $\mathcal B(r)=(1+r)B/q$, so $B/L=\mathcal B/G$. For any $\kappa>0$, the rational function $D_\kappa(r)=\mathcal B(r)-\kappa G(r)$ has linear part of slope $1/q$ and only simple poles. Its residue at the pole $-p$ is
$$
 \sum_{b_u=p} W_u(-p)\ h(p;p)\ [d_0-d_1p-\kappa\nu(p)].             \tag{9}
$$
This uses (3). The factors outside brackets are positive. The bracket is strictly decreasing for $0\le p\le1$ and the zero pole has positive residue. At every $p\ge1$ it is automatically strictly negative, since $\nu(p)\ge0$ and $d_0-d_1=-A<0$. Hence in increasing order of $p$ the residues are positive first, then possibly zero or negative; they cannot switch back to positive.

Write these residues as $C_p$. Then
$$
 D_\kappa'(r)=1/q-\sum_p \frac{C_p}{(r+p)^2},\qquad
 D_\kappa''(r)=2\sum_p \frac{C_p}{(r+p)^3}.
$$
At any zero of $D_\kappa'$ the second derivative is strictly positive. Indeed the sum with squared denominators is $1/q>0$. Multiplying those summands by $1/(r+p)$ increases the relative weights of the earlier positive terms; more explicitly take $p_*$ the last pole of positive residue and bound the cubed-denominator sum below by $1/[q(r+p_*)]>0$. Since $D_\kappa'$ tends to $-\infty$ at zero and $1/q>0$ at infinity, it has exactly one zero.

At each stationary point of $K(r)=B/L$, choosing $\kappa=K(r)$ gives $D_\kappa(r)=D_\kappa'(r)=0$ and
$$
 K''(r)=D_\kappa''(r)/G(r)>0.
$$
The function $K$ diverges to $+\infty$ at both endpoints: the pole at zero belongs to $H$ but not $G$, and $G\to A>0$, $H\to0$ at infinity with $H=O(1/r)$. Hence $K$ has an interior minimum; every stationary point is a strict local minimum with positive curvature, so there is just one. The sign of $K'$ is negative before the minimum and positive afterwards. Passing to the decreasing coordinate $x=1/(1+r)$ swaps the two sides as well as the signs, while the increasing map $K\mapsto K/(1+K)$ preserves them. Both changes preserve uniqueness and positive curvature at the minimum. For rational hazards one may multiply $\mathcal B' G-\mathcal B G'$ by $\prod_{p}(r+p)^3$, once per distinct pole, to obtain a rational polynomial with precisely one positive zero. This gives an exact scalar reduction by rational bisection.

No hazard-sum condition is needed. In particular the proof covers the entire open parameter cube, not only a localized mass window. This result is independent of any exterior certificate and does not prove that other buyer patterns, other sellers or other tie rules attain their unrestricted minima in this family.


## 5. Explicit global displacement bound

Let $r_0$ be the unique minimizing point, $\kappa=K(r_0)$, and $p_*$ the last positive-residue pole for this $\kappa$. In particular
$$
 0\le p_*<d_0/d_1<1.
$$
For any $r>0$, the exact identity
$$
 \frac{1}{r+p}=\frac{1}{r_0+p}
             -\frac{r-r_0}{(r_0+p)^2}
             +\frac{(r-r_0)^2}{(r_0+p)^2(r+p)}
$$
and $D_\kappa(r_0)=D_\kappa'(r_0)=0$ give
$$
 \begin{aligned}
 G(r)(K(r)-\kappa)
  &=(r-r_0)^2\sum_p\frac{C_p}{(r_0+p)^2(r+p)}\\
  &\ge \frac{(r-r_0)^2}{q(r+p_*)}
   \ge \frac{(r-r_0)^2}{q(r+d_0/d_1)} .
 \end{aligned}                                                    \tag{10}
$$
Indeed the positive terms have $1/(r+p)\ge1/(r+p_*)$, the negative terms have the reverse inequality, and $\sum C_p/(r_0+p)^2=1/q$. Thus a point at odds gap at most $\epsilon$ from the optimum must satisfy
$$
      |r-r_0|\le\sqrt{\epsilon\,qG(r)(r+d_0/d_1)} .
$$
Every factor on the right is directly computable at the **tested** point given the hazard vector. The same bound holds using an independently certified lower bound $\kappa_{\rm lo}\le\kappa$ and $\epsilon=K(r)-\kappa_{\rm lo}$. Taking the limit at the optimum also gives
$K''(r_0)\ge2/[qG(r_0)(r_0+d_0/d_1)]$.


## 6. Small independent algebra check, not the proof

Run [verify_true_radial.py](verify_true_radial.py) with Python 3.10+ and assertions enabled. It uses only standard-library rational arithmetic. On five fixed hazard vectors the program constructs the money-unit tree at $x=1/2$, compares reserve losses by direct bid choice on all cells, independently expands every path into simple fractions, compares their residues to (2)–(3), checks the signs and ordered ratios up to pole one, brackets a stationary point and tests (10) at three rational gaps. It includes vectors whose pole range extends beyond one.

~~~sh
python3 -B verify_true_radial.py
~~~

Expected tree sizes are 2, 3, 9, 33, 33; reserve probe counts 8, 10, 24, 70, 90; distinct pole counts 1, 2, 8, 32, 32. The script is a finite consistency check. The all-hazard assertion, uniqueness, and displacement proof are analytic, not inferred from these examples.
