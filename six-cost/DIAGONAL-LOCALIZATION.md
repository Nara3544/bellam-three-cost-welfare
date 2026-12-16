# Six costs: a six-variable localization for the equal-profit witness family

This is a statement about the corrected equal-profit family, not an unrestricted lower bound. Set K₊=236953/50000=4.73906. For the six-cost version of the threshold tree, any family member with ratio below K₊/(1+K₊) satisfies

    center=(6864979,8810284,10139344,11094941,11901826,9129608),
    floor((center_i−2000000)·2³²/10⁸) ≤ 2³² z_i ≤ floor((center_i+2000000)·2³²/10⁸),
    z=(a₁,a₂,a₃,a₄,a₅,s=1−x).                                            (A)

**Forced rational majorant, any k.** Let m=k−1, Y_i=x (or more generally positive nonincreasing high profits normalized by q), P_i=∏_{l≤i}(1−a_l), P₀=1, q=P_m. Seller costs are 0 and c_i=1−P_iY_i, mass at zero q, masses f_i=q a_i/P_i. Define U_i=1−P_{i−1}Y_i, W_i=a_iY_i, D_i=1−Y_i+∑_{l<i}W_l, Z_i=D_i+W_i. Gains divided by q are e(U_i)=D_i and e(c_i)=Z_i; put M=1−q(1+∑W_i) and d=M/q. Here e(v)=∑ f_j(v−c_j)⁺/q includes the zero seller.

Replace each low cutoff t_j(v) in the raw recursion by c_j, recursively, **without clipping**. This gives h(v)=K+[∑_{0<c_j<v} f_j(v−c_j)h(c_j)/q−d]/e(v). On [c_j,c_{j+1}], with c₀=0 and positive v, write it as

    h(v)=K+A_j−L_j/e(v),
    A₀=0,  L₀=d,
    A_j=A_{j−1}+a_j(K−L_{j−1}/Z_j),
    L_j=(1−a_j)L_{j−1}+a_j K Z_j.

Indeed, the slope ratio of numerator and denominator on this interval is A_j=(1−a_j) A_{j−1}+a_j h(c_j), by the cumulative probability jump. Continuity at c_j gives L_j−L_{j−1}=Z_j(A_j−A_{j−1}). Every L_j is strictly positive, so h is strictly increasing even if h(c₁)<0. Inductively the unclipped raw tree score at any low node v is at most h(v), since t_j(v)≤c_j and each coefficient is nonnegative. No clipping or positivity assumption is being used.

The weighted recursion identity of the witness tree shows 1−S_raw = B−K L, where B,L are the retained welfare and lost gains respectively for the family (L here does not denote a state). Therefore B/(B+L)<K/(1+K) implies

    q ∑ W_i h(U_i) > 1.

**Polynomial.** On the diagonal Y_i=x we have Z_j=D_{j+1}. Write K=k′/t (k′=236953, t=50000). Expand t[1−q∑W_i h(U_i)] as

    t−q k′ ∑ W_i(1+∑_{j<i}a_j) + ∑ N_i/D_i,
    N₁=t q W₁ L₀,
    N_i=t q [W_i L_{i−1} + L_{i−2} a_{i−1}∑_{l≥i} W_l]  (i>1).

The checker multiplies by the positive product of D_i, builds this polynomial in (a₁,…,a₅,s), and verifies nonnegativity outside (A). It uses exact Bernstein conversion with unbounded integers and a common positive rescaling, then downward-rounded dyadic de Casteljau arithmetic. Rescaled coefficients have absolute value at most 2^60, and every pair sum is bounded by 2^61. Subdivision visits both children. Only boxes entirely contained in (A) may be deferred; dyadic bounds are tracked exactly with a 32-bit fractional grid. The checker proves 2435 leaves by sign and defers 353 inside (A). This completes the localization implication, independent of any unrestricted outer proof.

[Standalone checker](verify_diagonal_localization.py).
