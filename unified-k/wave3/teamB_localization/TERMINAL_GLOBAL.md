# Terminal equality beyond the ordered cone

Take an attaining seller at k≥8 with the finite one-high buyer of
continuous/ADJACENT §2, normalized high value 1 and costs 0 through
c_m as in EXPOSURE. Use K=γ_k/(1−γ_k)≤91/20 by the k=8 witness.
Full high activation means n(θᵢ(1))>0 for every positive rank.
The cutoffs are nondecreasing in rank since missing a rank implies
missing every higher rank. Assume n(θ₁(1))>0, where n=N_K/λ is the scaled canonical envelope.
Then Y_{m−1}=Y_m. No ordering assumption on the earlier ranks is
needed. This leaves the case of an inactive first high branch open.

## Frozen certificate and top hazard

By EXPOSURE, Y_{m−1}≥Y_m. Suppose strict. Put b=f_m, q=f₀,
P=q/(1−b), x=Y_m, U=1−Px>c_{m−1}, N=n(U), zᵢ=fᵢ(1−cᵢ)/q,
Z=Σ_{i>0} zᵢ. All cutoffs are positive. In particular a reserve
near zero can miss rank one, so all positive bid profits at 1
are strictly below q, i.e. Yᵢ<1 and Z≤Σ aᵢ. Thus 1/q≥exp Z.
The canonical high equality gives N≥1/(qZ). Since N≤K+1,
Z<4 by monotonicity of exp(Z)/Z for Z≥4.

At every positive maximum in the canonical recursion fix a maximizing
argument, recursively using zero for zero terms. This finite tree
yields a lower bound on the high score whenever its chosen arguments
remain allowed: take each fixed argument instead of maximizing, and
use nonnegativity at discarded children. At the attaining seller
the bound equals one. All nearby sellers have high test ≤1 at this
same K by the definition of γ_k and finite-support/THEOREM (D)–(F).

Use normalized gains E/q and edge numerators fᵢ(v−cᵢ)/q. Let H
be the sum of nonroot weights, each child receiving the parent
weight times its edge numerator divided by E(child)/q. Vary b
keeping x and the conditional law below c_m fixed. Thus
c_m=1−q x moves but U stays fixed. At the high value rank m−1
strictly beats rank m whenever the former is feasible, so all
earlier high cutoffs stay fixed. All lower arguments are ≤U<c_m,
so their cutoffs and normalized gains stay fixed too. The only
changes inside their equations are via d=M/q=1/q−1−Z, with
d'=1/[q(1−b)]−x. Differentiating the frozen lower bound uses
−H for its normalized derivative in d by unfolding. Since the root
score is q times the normalized sum and z_m=bx, stationarity gives

    0=−1/(1−b)+qxN−qH d',   N=(1+H)/(qx(1−b))−H.             (1)

## Moving the top price

Now increase x at fixed masses, preserving the strict gap. Earlier
high cutoffs again stay fixed and d decreases at speed b. If the
chosen top child is below U, the entire certificate stays feasible
and the score increases at speed qb(N+H)>0, impossible. Otherwise
move just this child with U, at speed −P. It stays above c_{m−1}.
Every earlier cutoff there can only increase as its value decreases:
at a fixed reserve, profit maximization selects weakly higher
acceptance as value rises by the two optimality inequalities.
Thus all descendants stay feasible. The derivative in the child's
value v of its frozen score at U is

    [ (K−N)(1−b) + Σ_{0<i<m} fᵢ n(θᵢ(U)) ] / E(U)
      ≤ [K(1−b)−qN]/E(U),

by monotonicity of the envelope. This uses no differentiability
of any cutoff or envelope. The right derivative of the frozen
high score must be nonpositive. Therefore with D=E(U)/q,

    D(N+H) ≤ x(K−P N),   D=1−x+Z−bx.

Moreover Z−bx≥(1−q−b)(1−c_{m−1})/q≥(1−P)x
by the final strict gap. Thus D+xP≥1 and

    N+(1−x+Z−bx)H ≤ Kx.                                     (2)

## Root mass lower bound, including holes

Partition positive ranks by successive suffix records, starting
at j=1 and ending a block at the first l≥j maximizing Y over
ranks ≥j. Then restart at l+1. All high cutoffs of the block
are equal to 1−qY_l/F_{j−1}: this lies in [c_{j−1},c_j)
by the preceding record and strict ordering of costs (for j=1
use positivity). Up to that reserve the preceding contact or the
reserve itself can miss j while matching or beating all higher
bids. Above it no bid below c_j can beat c_l and the intervening
cost bids are strictly dominated by c_l. For reserves above c_l
the conclusion follows from feasibility. Ties use lower acceptance.

At this cutoff E/q=1−Y_l+Σ_{i<j} zᵢ≤1−x+Σ_{i<j} zᵢ.
All first-level children are present and choosing an earlier
argument only reduces the denominator. Their combined weight is
at least the left rectangle sum for 1/(1−x+t) on [0,Z] with
the block widths. Hence H≥log(1+Z/(1−x)).

Finally verify_terminal.py covers Z∈[0,4], x,b∈[0,1] by rational
subdivision. It bounds N below using both (1) and exp(Z)/Z,
and H below by the positive atanh series through degree 51.
The coefficient of H in (1) is nonnegative. The lower bound on
D uses Z≥bx. Every surviving box strictly contradicts (2).
Run python3 -B verify_terminal.py: PASS 6363.

### Unfolding convention

For clarity let L_v=E(v)/q and g_vi=f_i(v−c_i)₊/q.
At a selected positive node L_v(n_v−K)=−d+Σ_i g_vi n_child.
A discarded child has constant score zero. Differentiation gives
L_v n_v' = −d' + (K−n_v)L_v' + Σ_i g_vi' n_child
+ Σ_i g_vi n_child'. Substitute this identity successively into
the derivative of Σ_i z_i n_child at the root. Every local source
receives exactly its incoming weight defined above, proving the
coefficient −H of d'. This also applies to one-sided variations
when all moving arguments are feasible and the gains have one-sided
derivatives. It requires no differentiation of the maximizing map.
