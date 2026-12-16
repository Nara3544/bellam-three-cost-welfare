# Interior attainment, strict activation and strict decrease in the true staircase family

This is a theorem about the explicit threshold-tree family of [TRUE-RADIAL](TRUE-RADIAL.md). It does **not** identify the unrestricted worst-case value at arbitrary finite support. The only other dependency is the [last-hazard refinement](LAST-SPLIT.md). All arguments below are analytic.

## Theorem

For $m\ge1$ positive seller costs plus zero, let $k_m$ denote the infimum of the true adverse threshold-tree welfare **odds** $K=B/L$ over $(a_1,\ldots,a_m,r)\in(0,1)^m\times(0,\infty)$. We use $r=(1-x)/x$, $P_i=\prod_{j\le i}(1-a_j)$, $q=P_m$, $p_i=\sum_{j\le i}a_j$, $A=p_m$. Write
$$
 C=(1+r)/q,\qquad d=C-1-r-A,\qquad
 K=\frac{C+dH}{G},
$$
where $G=(1+r)L/q$ and $H$ is the total nonroot tree weight. Then:

1. At **every interior stationary point** of the joint objective (not merely at a global optimum), $d<Kr$. Thus the first raw threshold-tree coefficient is strictly positive.
2. For each $m$, the family infimum is attained in the open domain. Its nonempty minimizing set is compact.
3. $k_{m+1}<k_m$. Therefore the true family welfare ratios $k_m/(1+k_m)$ also decrease strictly. Splitting the last hazard of **any** minimizing tree by the rule of LAST-SPLIT supplies an explicit witness of strict decrease.

This does not assert that the hazard vector is unique, that stationarity in the radial variable alone implies activation, or that an arbitrary adverse extremal instance has this form.

## 1. Two global estimates for the tree

At any fixed parameters,
$$
 A\le G\le A+A^2/4,\qquad d\ge A^2/2.                         \tag{1}
$$
Indeed, set the parameter $D=0$ in the arithmetic recursion of LAST-SPLIT §2. Its bounds $1\le n_i(t)\le1+p_i$ follow directly by induction from the positive recursion with $D=0$. At $t=0$ that proof gives the sharper estimate
$$
 n_i(0)\le 1+\frac{\sum_{j\le i}a_jp_{j-1}}{r+p_i}
            \le 1+\frac{p_i}{2}.
$$
The root sum $G=\sum_j a_j n_{j-1}(0)$ yields (1) since $\sum_j a_jp_{j-1}\le A^2/2$. Also $1/q\ge e^A\ge1+A+A^2/2$ and $d=(1+r)(1/q-1)-A$.

## 2. A first-hazard direction keeping the suffix fixed

Fix $u=a_1$, $R=r+u$, the remaining hazards, and vary $u$ while keeping **$R$ fixed**, so $r=R-u$ changes. Use the suffix tree at radial coordinate $R$ and hazards $(a_2,\ldots,a_m)$, with sum $p$, survival $q_0$ and quantities $G_0,H_0$. The empty suffix is permitted: $p=G_0=H_0=0$, $q_0=1$, with only the root node. For every suffix node $i$ including the root, let $w_i,h_i,b_i$ be its weight, price-coordinate coefficient and gain coordinate in the notation of TRUE-RADIAL. Thus $w_{\rm root}=1$, $h_{\rm root}=0$; only nonroot nodes require a $b_i$ below. Put
$$
 \ell_i=1-h_i\in[0,1],\qquad c_i=w_i\ell_i,\qquad
 J=\sum_i c_i=1+e,\qquad e\ge0 .
$$
Here $c_i$ is an auxiliary coefficient, **not** a seller cost. The suffix nonroot nodes satisfy $\ell_i\le b_i$, so
$$
 e\le\sum_{i\ne{\rm root}}w_i b_i=G_0-RH_0.                 \tag{2}
$$

Inserting the first hazard multiplies each old price coefficient by $1-u$ and adds $u$ to every old nonroot gain coordinate. To see this, all old survivals acquire the common factor $1-u$, so the ratios entering their edge gains are unchanged and every old child formula for $h$ scales by $1-u$. The new first edge at the old node has gain $u(1-h_i)$; its contribution to the coordinate change is $u(1-h_i)$ in addition to $u h_i$ from the price coefficient, giving $u$ in total. Thus all old node denominators $R+b_i$ and weights are unchanged. Each node also has a possible new first-rank child, necessarily a leaf with coordinate $u h_i$ and denominator $R-u\ell_i$; a zero gain contributes nothing. This proves the exact identities
$$
 G=G_0+uJ,\qquad
 H=H_0+uH_1,\qquad H_1=\sum_i\frac{c_i}{R-u\ell_i},
 \qquad H'=\sum_i\frac{c_i R}{(R-u\ell_i)^2}.               \tag{3}
$$
Primes in §§2–3 hold the suffix and $R$ fixed. Also
$$
 C=\frac{1+R-u}{(1-u)q_0},\quad d=C-(1+R+p),\quad
 C'=d'=\frac{R}{(1-u)^2q_0}>0 .
$$
With $\kappa=K$ at the point under test and held constant in the derivative, define $T=C+dH-\kappa G$. Then
$$
 T'/\kappa=\frac{C'(1+H)}{\kappa}+\frac d\kappa H'-J,
 \qquad K'=T'/G.                                            \tag{4}
$$

## 3. Failure of strict activation gives a descent direction

Suppose $D=d/\kappa\ge r$. We prove $T'>0$, so decreasing the first hazard and increasing $r$ by the same small amount strictly improves the ratio, contradicting joint stationarity. Write $\tau=d/C\in(0,1)$, so $D=G/(H+1/\tau)$.

**First bound.** The root term in $rH'-J$ is $R/r-1=u/r$. Each other term is at least $c_i(r/R-1)=-u c_i/R$. Thus
$$
 DH'-J\ge rH'-J\ge u/r-ue/R .                             \tag{5}
$$
This is sufficient whenever $e\le R/r$, since $C'>0$.

**Second bound.** From (3), $H'\ge H_1$ and $H'\ge J/R$. Therefore
$$
 G-\frac{J(H+1/\tau)}{H'}
 \ \ge\ G_0-RH_0-R/\tau
 \ \ge\ e-R/\tau .                                          \tag{6}
$$
The $uJ$ term cancels against the bound $uJH_1/H'\le uJ$. Hence $e\ge R/\tau$ also suffices, with $DH'\ge J$.

**Remaining interval.** We need only consider $1<R/r<e<R/\tau$, in particular $\tau<r$. Since $C(1+H)\ge\kappa G$,
$$
 \frac{C'(1+H)}{\kappa}\ge
 \frac{RG}{(1-u)(1+r)}
 \ \ge\ \frac{Re}{1+r}.
$$
Together with (5), positivity follows if
$$
 \frac{R^2}{u(1+r)}>1-\frac{R}{re} .                       \tag{7}
$$
If $r\ge1/3$, then $R^2=(r+u)^2\ge4ru$ implies the left side is at least one, proving (7).

For $r<1/3$, apply (1) to the suffix. The bound $1<e\le G_0\le p+p^2/4$ implies $p>4/5$. On the other hand,
$$
 \tau=1-\frac{(1-u)(1+R+p)q_0}{1+r}
       \ \ge\ 1-(1+p)e^{-p},
$$
since $(1-u)(1+R+p)\le(1+r)(1+p)$ and $q_0\le e^{-p}$. The right side increases with $p>0$. Its values at $4/5$ and $7/5$ exceed $1/6$ and $1/3$ respectively; use $e^y>1+y+y^2/2+y^3/6$ at both arguments. Thus $1/6<\tau<r<1/3$ and $p<7/5$. It follows that $e\le p+p^2/4<2$. The left side of (7) is at least $4r/(1+r)>4/7$, and the right side is below $1-1/e<1/2$. This proves (7) in the only remaining case. Here exponentials use the natural base, not the auxiliary variable $e=J-1$.

The contradiction proves strict activation at every interior stationary point. The proof required neither a sign guess for the raw subtree derivative nor an upper bound on the number of hazards.

## 4. Attainment and strict improvement by induction

Fix $m$ and a sequence in a bounded odds sublevel $K\le K_{\max}$. The bound $G\le m+m^2/4$ and $C\le K_{\max}G$ imply upper bounds for $r$ and $1/q$. In particular hazards stay bounded away from one. Since $C\ge1$, (1) gives a positive lower bound for $A$. Thus $d$ is bounded below by a positive number, and $dH\le K_{\max}G$ bounds $H$ above.

Pass to a subsequence along which the hazards and $r$ converge to their closed-domain limits. Let $j$ be the first strictly positive limiting hazard, which exists by the bound on $A$. The root child of rank $j$ contributes $a_j/(r+p_{j-1})$ to $H$. Since $p_{j-1}\to0$, bounded $H$ rules out $r\to0$. Hence only vanishing hazard coordinates can reach a boundary.

The finite recursions for $G,H$ extend continuously to zero hazards with $r>0$ and every hazard below one. Each zero hazard has zero edge gain, does not affect cumulative sums or survival, and its descendants make zero contribution along that edge. Deleting these zero coordinates yields exactly the shorter positive tree, with the same limiting odds. This continuity establishes the required compactness argument without interpreting coincident zero-weight nodes as genuine atoms.

For $m=1$ no coordinate can vanish because $A$ stays positive, so a minimizing subsequence attains its infimum in the open domain. Inductively suppose the family minima through $m$ are attained and strictly decrease. A minimizing $m$-step vector is an interior stationary point, hence strictly activated by §3. The last-hazard split (1) of [LAST-SPLIT](LAST-SPLIT.md), at $\kappa=k_m$, produces a genuine $(m+1)$-step tree with odds strictly below $k_m$. Thus $k_{m+1}<k_m$. Any boundary subsequential limit of a minimizing sequence for $m+1$ would reduce to a shorter tree with odds at least $k_m$, a contradiction. The limit is interior and attains the infimum. The same subsequence argument for arbitrary sequences of minimizers proves compactness of the minimizing set.

In particular, for each fixed support count there is a **uniform strictly positive activation margin on the minimizing set**, by continuity and compactness. This final assertion does not supply a numerical lower bound independent of $m$.
