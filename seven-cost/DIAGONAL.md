# Seven costs: unique global minimum of the equal-profit family

**Result and scope.** For the seven-cost staircase family defined below, the global minimum of the instance-optimal welfare ratio lies between
$$
 \frac{82224527686805553773532258562829601032781477292846}{10^{50}}
 \quad\text{and}\quad
 \frac{82224527686805553773532258562829601032781477292847}{10^{50}}.
$$
There is a unique minimizing parameter vector. This establishes an unrestricted **upper** bound, not an unrestricted lower bound. A distinct ordered-branch localization theorem is needed to assert unrestricted equality. The proof is a generalization of the [six-cost diagonal argument](../six-cost/DIAGONAL-FINE.md), not a new global structural assertion.

## 1. Definition

Use adverse ties and opt-out at zero profit. For $0<a_1,\ldots,a_6,x<1$, set $s=1-x$, $P_i=\prod_{\ell\le i}(1-a_\ell)$, $P_0=1$, $q=P_6$. The seller has cost zero with mass $q$ and $c_i=1-P_i x$ with masses $f_i=q a_i/P_i$. Write
$$
 M=1-q(1+x\sum_i a_i),\quad E(v)=\sum_{i=0}^6 f_i(v-c_i)^+.
$$
The buyer is the normalized threshold tree: begin at $(v,w)=(1,1)$ and generate, for each $0<c_i<v$, a child with
$$
 v'=c_i-a_i(v-c_i)/(1-a_i),\qquad w'=w f_i(v-c_i)/E(v').
$$
All child values lie in $[s,c_i)$ with $v'\ge c_{i-1}$, so every denominator is positive. There are 33 distinct values: root children are $s,c_1,\ldots,c_5$, and a node in $(c_{i-1},c_i]$ has child ranks $1,\ldots,i-1$ landing strictly inside their steps if the parent is below 1. Distinct incoming ranks occupy disjoint half-open intervals; the affine rank map has nonzero slope, so tracing a value backwards determines its path. This agrees with [the staircase counting argument](../continuous/rate/UNIQUE-BUYER.md), without assuming extremality.

For every $v\le1$ the positive-cost node profits $qx-(1-v)F_i$ are nonincreasing. The reserve crossing for missing each cost is precisely its child value. Below the crossing the edge's lost gain occurs; from the crossing onward its child shuts down, contributing the same weighted gain. An adverse tie can contribute both. The root shutdown contributes only nonnegative loss. Thus reserve zero minimizes loss, and the actual optimal-reserve ratio, before the common tree normalization, is
$$
 F=\frac{B}{B+L},\qquad B=1+M\sum_{v\ne1}w_v,\qquad L=\sum_{v\ne1}w_v E(v)>0 .
$$
Equivalently, writing $n$ for the **raw tree recursion without clipping**
$$
 n(v)=K+\frac{\sum_{0<c_i<v} f_i(v-c_i)n(v'_i)-M}{E(v)}
$$
at nonroot nodes gives $B-KL=1-q\sum W_i n(U_i)$, with $W_i=a_i x$, $U_i=1-P_{i-1}x$. Multiply by $w_v E(v)$ and sum over nonroot nodes: all terms below the first generation cancel.

## 2. Coarse localization

Write $z=(a_1,\ldots,a_6,s)$,
$$
 u=(5630308,7157420,8265670,9060784,9686575,10241737,8667352),\quad
 K_*=462573/100000,\quad K_0=46257295580142/10^{13}.
$$
At $z=u/10^8$, direct rational recursion in the Hessian checker proves $B/L<K_0<K_*$. Thus any minimizing sequence eventually lies in the strict $K_0$ sublevel.

The increasing forced upper recursion $h$ at $K_*$ and its two-state representation are established in [DIAGONAL-LOWER.md](DIAGONAL-LOWER.md), independent of any ordered localization. Set $D_i=s+\sum_{j<i}W_j$, $Q=\prod_{i=1}^6D_i$. Then $P(z)=Q[1-q\sum W_i h(U_i)]$ is polynomial. For $B/L<K_*$ one must have $P(z)<0$. The coarse verifier proves $P(z)\ge0$ outside the closed box
$$
 \left\lfloor\frac{(u_i-2600000)2^{32}}{10^8}\right\rfloor
 \le 2^{32}z_i\le
 \left\lfloor\frac{(u_i+2600000)2^{32}}{10^8}\right\rfloor .
$$
In particular $|10^8 z_i-u_i|\le2600100$. The generator builds $100000P$ with 64,633 sparse monomials over unbounded integers and converts it to normalized Bernstein multidegree $(8,7,6,5,4,3,7)$ using the guarded row-sum and binomial-scale method in [BYPASS.md](BYPASS.md). The consumer checks signed inputs bounded by $2^{61}$, bisects using floor-rounded averages and retains both children unless their coefficients already certify the sign. It tracks all box endpoints exactly on the $2^{-32}$ grid, aborting if a split is not exact. Only fully contained boxes may be deferred. Replay gave 3,537 sign leaves and 322 inner leaves, 3,858 internal calls, maximum internal depth 52.

## 3. Fine localization

At $K_0$, start with the box of radius $2600100/10^8$ proved above. The correction identity and mean-value coefficient test in [six-cost DIAGONAL-FINE §§1–2](../six-cost/DIAGONAL-FINE.md) apply verbatim with six positive rows, $q=P_6$, seven axes and all index ranges extended by one. Explicitly put $v=U_i+P_{i-1}y$, $0\le y\le W_i$, and
$$
 L_0=M/q,\quad L_i=(1-a_i)L_{i-1}+a_iK_0 D_{i+1},\qquad
 J_j=q\left(\prod_{\ell<j}D_\ell\right)L_{j-1}.
$$
The state $L_i$ is distinct from the total lost gain $L$. For $j<i$ let $H_{ij}=\prod_{j<\ell<i}(1-a_\ell)$, $t=a_jH_{ij}(x-y)$, $g=W_j-t$. Then $g$ is normalized gain and $t$ the child coordinate. Write $h_i(y),n_i(y)$ for the forced and raw formulas. Set
$$
 T_i(y)=q\left(\prod_{\ell<i}D_\ell\right)(D_i+y)(h_i(y)-n_i(y)).
$$
Subtract the two recursions, using $h_j(W_j)-h_j(t)=L_{j-1}g/[(D_j+t)D_{j+1}]$. This gives
$$
 T_i(y)=\sum_{j<i}\left(\prod_{j<\ell<i}D_\ell\right)g\frac{D_j}{D_j+t}
 \left[T_j(t)+J_jg/D_{j+1}\right],\quad
 Q(B-K_0L)=P(z)+C(z),
$$
$$
 C(z)=\sum_i\left(\prod_{\ell>i}D_\ell\right)W_iT_i(0)\ge0 ,
$$
where $P$ is now the forced polynomial at $K_0$. All these are identities on the open parameter cube, whether or not the raw recursion is a canonical prefix.

On each subbox use lower Bernstein controls $p_k$ for $P$, and directed interval derivatives $I_i$ of $C$ over the entire subbox. The checker first accepts if all $p_k\ge0$ or $\min p_k+\inf C\ge0$. Otherwise, for midpoint $b$, widths $w_i$ and degrees $n_i$, test for every index tuple
$$
 p_k+\inf C(b)+\sum_i\inf\left(I_i\,\frac{w_i(2k_i-n_i)}{2n_i}\right)\ge0.
$$
This follows by applying the mean-value theorem on the segment from $b$ to the tested point. For the resulting derivative vector, the affine function has exactly the displayed knot offsets in normalized Bernstein form; the bound is valid pointwise without a single common supporting plane.

The generator uses integer binomial transforms on the starting box exactly as in the six-cost argument, with denominator $10^8$ per coordinate power and division by the polynomial scale $10^{13}$, finally rounding down to grid $2^{-60}$. The consumer checks coefficient bounds $\pm 2^{60}$ and subdivides with downward-rounded averages. The physical box denominator is $10^8 2^{19}$; a split must be exact. Directed correction intervals use signed 128-bit products, division adjusted for signed truncation, grid $2^{-54}$, and checked endpoint bounds $\pm450\cdot2^{54}$. The center and each derivative offset converted to coefficient units fit $\pm2^{55}$, leaving the signed 64-bit sums safe. The fallback depth guard aborts. The only accepted deferred boxes are entirely within $|10^8 z_i-u_i|\le750$. Replay gave 250,341 calls to depth 96: 128 deferred leaves, 1,736 polynomial sign leaves, 5,951 direct-correction leaves, 117,356 affine leaves.

## 4. Unique minimum and certified enclosure

Convert the final coordinate back from $s$ to $x$. The previous box is strictly inside the closed box with endpoints
$$
 (7378,9380,10832,11875,12695,13423,119710)/2^{17},\quad
 (7381,9383,10835,11878,12698,13426,119713)/2^{17}.
$$
The final checker evaluates $F=B/(B+L)$ and its first and second derivatives by interval automatic differentiation on the $2^{-224}$ grid as in [six-cost DIAGONAL-HESSIAN](../six-cost/DIAGONAL-HESSIAN.md). In zero-based indexing, a row $j$ has value $1-P_jx(1-z')$, $e_j(z')=1-x+x(\sum_{i<j}a_i+z')$, and each earlier rank $i<j$ has $r=(1-z')\prod_{i<\ell<j}(1-a_\ell)$, $g=a_ix(1-r)$, child offset $a_ir$, child weight $wg/e_i(a_ir)$. Root is $(6,1)$; zero-gain branches are harmless. The checker propagates $L=q\sum w_{\rm parent}g$.

On the box expanded by one tick on all sides, congruence by the nonsingular fixed integer matrix in the checker gives minimum row diagonal-dominance margin at least $328660517832/10^6$; its squared Frobenius norm is 6,723,171. Hence $\nabla^2F>I/24$. At the fixed rational probe $c$ in the checker, $24\|\nabla F(c)\|<10^{-53}$ and the distance to the boundary is greater than $10^{-6}$. Strong convexity makes the compact-box minimum interior and unique, and bounds its distance to $c$ by $10^{-53}$. Its value is between $F(c)-12\|\nabla F(c)\|^2$ and $F(c)$, giving the stated 50-decimal enclosure. Since the box contains a rational strict-sublevel witness, and points outside it cannot be in that sublevel, this is the global family minimum.

## Replay

Use Python 3.10+, NumPy and a C++20 compiler with signed 128-bit integers. Keep assertions enabled and require both processes of each pipe to exit successfully.

~~~sh
set -eo pipefail
g++ -std=c++20 -O3 -march=native -fopenmp verify_diagonal_localization.cpp -o coarse
OPENBLAS_NUM_THREADS=1 python3 -B verify_diagonal_localization.py | ./coarse
g++ -std=c++20 -O3 -march=native verify_mvt.cpp -o mvt
OPENBLAS_NUM_THREADS=1 python3 -B verify_mvt.py | ./mvt
python3 -B verify_diagonal_hessian.py
~~~

Expected summaries (intermediate progress lines omitted):

~~~text
PASS coarse sign 3537 inner 322 depth 52 internal calls 3858
PASS 250341 depth 96 inner 128 sgn 1736 cr 5951 af 117356
PASS: strict rational witness and localization-box containment
range 82224527686805553773532258562829601032781477292846 82224527686805553773532258562829601032781477292847
~~~
