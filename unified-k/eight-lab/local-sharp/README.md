# Exact local stationary isolation for the eight-cost diagonal family

**Local result only.** The true adverse-tie threshold-tree ratio has a unique minimum on the explicit outer cube below. Its stationary point lies strictly inside the inner cube, and its welfare value is enclosed between adjacent multiples of $10^{-55}$. This corroborates and sharpens the [earlier 50-place local enclosure](https://github.com/Nara3544/bellam-three-cost-welfare/blob/b6206ae402259ca6768c1578b52257a9861b9814/unified-k/eight-lab/A2.md) for the same point. It neither localizes the global diagonal minimum nor gives a lower bound for the unrestricted eight-cost guarantee.

## 1. Objective and chart

Take seven positive seller hazards $a_j\in(0,1)$ and physical radius $r>0$, giving eight costs including zero. Write $p_i=\sum_{j\le i}a_j$, $P_i=\prod_{j\le i}(1-a_j)$, $p_0=0$, $P_0=1$, $q=P_7$, $x=1/(1+r)$, and let $B,L$ be the unnormalized best-reserve welfare and loss of the actual independent threshold-tree buyer. We use the economic identity in [TRUE-RADIAL §§1–2](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/continuous/rate/TRUE-RADIAL.md):
$$
K=B/L=(C+dH)/G,\qquad C=(1+r)/q,\qquad d=C-1-r-p_7,\qquad F=K/(1+K).
$$
Here $F$ is welfare divided by first-best welfare; $G=(1+r)L/q>0$ and $H$ is the sum of nonroot buyer weights. The calculation itself requires no raw activation or ordering assumption on the hazards. No last-hazard refinement inequality from [LAST-SPLIT](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/continuous/rate/LAST-SPLIT.md) is used.

Use coordinates $z=(a_1,\ldots,a_6,b,r)$ with $b=a_6+(1-a_6)a_7$ and inverse $a_7=(b-a_6)/(1-a_6)$. The upper chart is smooth and invertible on its physical domain. Both cubes share the exact rational vector $c=\texttt{CENTER}$ in [verify_local_sharp.py](verify_local_sharp.py). Their sup-norm radii are $R_o=10^{-5}$ and $R_i=10^{-58}$. The checker proves the entire outer cube physical: all seven hazard intervals are strictly contained in $(0,1)$, and $r>0$.

At a nonroot subtree coordinate $p_i+t$ set $Q=r+p_i+t$. For rank $1\le j\le i$ the outgoing gain is $g_j=a_j[1-(P_i/P_j)(1-t)]$ and the child coordinate is $p_{j-1}+s_j$ with $s_j=a_j(P_i/P_j)(1-t)$. The pair of subtree totals per unit incoming numerator gain is
$$
G_i(t)=1+\sum_j (g_j/Q)G_{j-1}(s_j),\qquad
H_i(t)=1/Q+\sum_j (g_j/Q)H_{j-1}(s_j).
$$
A root edge of rank $j$ has gain $a_j$ and targets coordinate $p_{j-1}$, so sum the corresponding pairs with weights $a_j$. At each root child $t=0$, the immediately preceding edge has identically zero gain and is absent for all derivatives. Every remaining edge at a root child has $P_i/P_j<1$, and descendants have $0<s_j<1$, so other live edges cannot miss the calculation because of a changing cost contact. Rank strictly decreases; all $Q$ are positive. A nonroot subtree with all preceding ranks live has $2^i$ nodes at prefix $i$, so the root-child sizes are $1,1,2,4,8,16,32$. Some of these 64 nonroot nodes can share a buyer value; their unnormalized weights then add. Thus this is one rational formula, smooth on an open set containing the outer cube.

## 2. All-box curvature and local root

The code propagates signed interval bounds for the primal, gradient, and Hessian through the finite tree using outward exact integer arithmetic with denominator $2^{265}$. It rounds every product and positive reciprocal outward. This encloses the Hessian of $K$ itself, not the Hessian of a cap residual.

Use the fixed invertible matrix $\mathcal A=\texttt{A0}/10^6$. On the outer cube, the lower Gershgorin margins of $\mathcal A^{\mathsf T}(\nabla^2K)\mathcal A$ are at least $\mu>0$, the minimum directed margin lower endpoint. For $v=\mathcal A w$, this gives
$$
v^{\mathsf T}(\nabla^2K)v\ge\mu\|w\|_2^2
\ge(\mu/\|\mathcal A\|_F^2)\|v\|_2^2.
$$
The exact rational lower floor for $\mu/\|\mathcal A\|_F^2$ is at least $1547/500$, everywhere on the stated outer cube. No bound at a larger radius is implied.

Set $g=\nabla K$. Construct an exact dyadic point matrix $P$ by rounding each interval for $(\texttt{J0}/10^{12})G(c)$ to its dyadic midpoint grid point. This only specifies the preconditioner; no claimed numerical inverse property is a premise. The inner cube passes the rational tests
$$
\sup_z\|I-PDg(z)\|_\infty\le 3/10^{10},\quad
\|Pg(c)\|_\infty\le 10^{-62},\quad
\|Pg(c)\|_\infty+R_i\sup_z\|I-PDg(z)\|_\infty<R_i .
$$
The matrix norm is the maximum absolute row sum. Along a segment in the inner cube, integrating the Jacobian gives a Lipschitz bound strictly less than 1 for $z\mapsto z-Pg(z)$. The last inequality makes it a self-map into the interior. Also $P Dg(z)$ is invertible by the norm bound, hence $P$ is nonsingular. Banach's theorem yields a unique stationary point $z_*$ in the inner cube. The strict Hessian bound on the larger convex cube makes $z_*$ its unique minimum and sole stationary point. The function $K/(1+K)$ is strictly increasing for this positive odds range, so the minimizers and stationary points of $K$ and $F$ coincide there; no separate all-box curvature claim for $F$ is needed.

## 3. Value and algebraicity

Let $m=\mu/\|\mathcal A\|_F^2$. The quadratic strong-convexity estimate at the rational center gives
$$
K(c)-\|\nabla K(c)\|_2^2/(2m)\le K(z_*)\le K(c).
$$
The first bound minimizes the quadratic lower model over all displacements. The second holds because the stationary point minimizes $K$ on the outer cube. Bound the center values and gradient magnitudes by directed intervals, and apply the increasing welfare transformation at positive endpoints. The following intervals use the common denominator $10^{55}$:

| Quantity | Lower numerator | Upper numerator |
| --- | ---: | ---: |
| Local odds $K(z_*)$ | 45436146362329279887110357413992489221035527794718926411 | 45436146362329279887110357413992489221035527794718926412 |
| Local welfare $F(z_*)$ | 8196122808638203740766950262248028729147701039549613172 | 8196122808638203740766950262248028729147701039549613173 |

These are enclosures, not declarations of a terminating decimal. The inner cube's chart image is strictly inside A2's expanded box in $(a_1,\ldots,a_7,x)$, identifying its earlier stationary point independently of comparing decimal digits. The rounded rational witness is strictly above this local value.

For an algebraic characterization, write the finite rational tree as $K=P_K/Q_K$ with $P_K,Q_K\in\mathbb Q[z]$ and $Q_K>0$ on the outer cube; the positive denominators of the tree and positive numerator of $G$ permit such a choice without cancellation. The rational system
$$
P_K-\kappa Q_K=0,\qquad
Q_K\partial_iP_K-P_K\partial_iQ_K=0\quad(1\le i\le8)
$$
has a unique solution in the inner cube times the certified odds interval. There are no zero-denominator roots there. If clearing the equivalent residual $T_\kappa=C+dH-\kappa G$ instead, hold $\kappa$ fixed when taking $\partial_i$: $\partial_i(QT_\kappa)=Q\partial_iT_\kappa$ on $T_\kappa=0$ for a positive clearing factor $Q$. The rational isolating system identifies a real algebraic tuple (apply quantifier elimination or elementary transfer between the real algebraic numbers and the reals). No expanded polynomial, minimal polynomial, or degree is claimed.

## 4. Replay and scope

From this directory, using Python 3.10+ with assertions enabled:

~~~sh
python3 -B verify_local_sharp.py
python3 -B audit_local_sharp.py
~~~

See [AUDIT.md](AUDIT.md) for the independent checks and hashes. No external input or numerical optimizer is needed to replay. The exact rational center and the two fixed matrices are certificate inputs.

The global-to-local bridge at a level strictly **above** the local value is still needed. One may use the round witness as a strict global upper bound for the relevant infimum; its welfare is below $819612280863820576/10^{18}$. One must exclude other diagonal profiles below a chosen higher reference, or compare rigorously isolated remaining cells. For unrestricted equality one also needs the off-diagonal handoff through that higher target. The $204903/250000$ first-drop milestone is lower than the local value and cannot replace either step. This result alone gives an upper witness, not a universal lower guarantee.
