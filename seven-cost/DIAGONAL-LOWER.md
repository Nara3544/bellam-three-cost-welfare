# Seven costs: quick unconditional lower bound for the diagonal family

This note only concerns the equal-profit witness family. We prove the exact unconditional lower bound K_D=inf B/L ≥ 231/50, equivalently B/(B+L) ≥ 231/281 for every family member, using the forced majorant at K₀=231/50. This lower bound does not assume unrestricted sharpness, a location for the diagonal minimum, or numerical stationarity.

**Forced rational majorant, any k.** Let m=k−1, Y_i=x (or more generally positive nonincreasing high profits normalized by q), P_i=∏_{l≤i}(1−a_l), P₀=1, q=P_m. Seller costs are 0 and c_i=1−P_iY_i, mass at zero q, masses f_i=q a_i/P_i. Define U_i=1−P_{i−1}Y_i, W_i=a_iY_i, D_i=1−Y_i+∑_{l<i}W_l, Z_i=D_i+W_i. Gains divided by q are e(U_i)=D_i and e(c_i)=Z_i; put M=1−q(1+∑W_i) and d=M/q. Here e(v)=∑ f_j(v−c_j)⁺/q includes the zero seller.

Replace each low cutoff t_j(v) in the raw recursion by c_j, recursively, **without clipping**. This gives h(v)=K+[∑_{0<c_j<v} f_j(v−c_j)h(c_j)/q−d]/e(v). On [c_j,c_{j+1}], with c₀=0 and positive v, write it as

    h(v)=K+A_j−L_j/e(v),
    A₀=0,  L₀=d,
    A_j=A_{j−1}+a_j(K−L_{j−1}/Z_j),
    L_j=(1−a_j)L_{j−1}+a_j K Z_j.

Indeed, the slope ratio of numerator and denominator on this interval is A_j=(1−a_j) A_{j−1}+a_j h(c_j), by the cumulative probability jump. Continuity at c_j gives L_j−L_{j−1}=Z_j(A_j−A_{j−1}). Every L_j is strictly positive, so h is strictly increasing even if h(c₁)<0. Inductively the unclipped raw tree score at any low node v is at most h(v), since t_j(v)≤c_j and each coefficient is nonnegative. No clipping or positivity assumption is being used.

The weighted recursion identity of the witness tree shows 1−S_raw = B−K L, where B,L are the retained welfare and lost gains respectively for the family (L here does not denote a state). Therefore B/(B+L)<K/(1+K) implies

    q ∑ W_i h(U_i) > 1.

**Polynomial.** On the diagonal Y_i=x we have Z_j=D_{j+1}. Write K=k′/t (k′=4620, t=1000). Expand t[1−q∑W_i h(U_i)] as

    t−q k′ ∑ W_i(1+∑_{j<i}a_j) + ∑ N_i/D_i,
    N₁=t q W₁ L₀,
    N_i=t q [W_i L_{i−1} + L_{i−2} a_{i−1}∑_{l≥i} W_l]  (i>1).

The checker multiplies by the positive product of D_i, builds this polynomial in (a₁,…,a₆,s), and verifies nonnegativity on the full closed unit cube. Construction uses unbounded Python integers; conversion uses exact signed 64-bit contractions after an explicit row-sum bound and a checked product of binomial divisors. The initial coefficients are scaled by one positive integer and rounded down, then all dyadic de Casteljau updates round down. The common scale gives endpoint magnitudes at most 2^60, and all pair sums are safe. Subdivision visits both children. The checker proves all 1,036 leaves by sign, maximum depth 47, and no box is deferred. The tensor has shape (9,8,7,6,5,4,8). Run the linked checker with Python 3.10+ and NumPy. Hence no diagonal instance violates the stated lower bound. This conclusion is independent of any unrestricted outer proof.


[Standalone checker](verify_diagonal_lower.py).
