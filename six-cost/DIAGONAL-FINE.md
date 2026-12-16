# Six costs: exact localization by a positive correction to the forced polynomial

**Claim.** Write the retained welfare and lost gains of the corrected threshold tree as B and L, and use odds K = 47390534928966 / 10¹³. For the parameters

    z = (a₁,a₂,a₃,a₄,a₅,s),   s=1−x,
    u = (6864979,8810284,10139344,11094941,11901826,9129608),

every family point with B/L < K satisfies |10⁸ z_i − u_i| ≤ 750 in every coordinate. In particular, converting the last coordinate to x, the point lies in the interior of the dyadic box with endpoints

    (8997,11546,13288,14541,15598,119104) / 2¹⁷,
    (9000,11549,13291,14544,15601,119107) / 2¹⁷.

The inclusion is direct integer arithmetic. The rational family witness has odds strictly below this K. No high-precision optimum or critical-point estimate is needed.

## 1. Exact algebraic decomposition

Since K<4.73906, the [coarse family localization](DIAGONAL-LOCALIZATION.md) gives |10⁸ z_i−u_i|≤2000100 (the slack of 100 also covers its floor rounding). This is the whole initial box for the present check.

Use the coarse proof's notation: P_i=∏_{j≤i}(1−a_j), P₀=1, q=P₅, W_i=a_i x, D_i=s+∑_{j<i}W_j, Z_i=D_{i+1}=D_i+W_i, Q=∏_{i=1}^5 D_i. Define E(v) as the seller's expected positive gain and M as its mean. Let h denote the increasing forced majorant at the present K. Its state is

    A₀=0,  L₀=M/q,  A_i=A_{i−1}+a_i(K−L_{i−1}/D_{i+1}),
    L_i=(1−a_i)L_{i−1}+a_i K D_{i+1}.

Here L_i is a state, distinct from the total lost gains L. Row i is v=U_i+P_{i−1}y with U_i=1−P_{i−1}x and 0≤y≤W_i. Then E(v)/q=D_i+y, c_i=U_i+P_{i−1}W_i, and h_i(y)=K+A_{i−1}−L_{i−1}/(D_i+y). Let n_i(y) be the **raw unclipped** low recursion for the witness tree. For each earlier positive cost j<i define

    H_{ij}=∏_{j<l<i}(1−a_l),   g=a_j[(1−H_{ij})x+H_{ij}y],
    t=a_j H_{ij}(x−y)=W_j−g.

Here g=f_j(v−c_j)/q is normalized gain; the corresponding child's value has row j coordinate t. A zero-gain branch can be included because all denominators are positive and the row index decreases. In the raw recursion that child's coefficient is n_j(t); the forced coefficient is h_j(W_j). Thus ε_i(y)=h_i(y)−n_i(y) satisfies

    (D_i+y) ε_i(y)=∑_{j<i} g [ ε_j(t) + L_{j−1} g / ((D_j+t)D_{j+1}) ].

Every term is nonnegative by induction. Set

    T_i(y)=q (∏_{l<i}D_l)(D_i+y) ε_i(y),   J_j=q (∏_{l<j}D_l) L_{j−1}.

The exact cancellation form implemented in the checker is

    T_i(y)=∑_{j<i} (∏_{j<l<i}D_l) g D_j/(D_j+t) [ T_j(t)+J_j g/D_{j+1} ].

The root's score is q∑W_i n_i(0), and the weighted tree identity gives 1−q∑W_i n_i(0)=B−KL, without any clipping or reserve optimality assumption. Consequently

    Q(B−KL)=P(z)+C(z),
    P(z)=Q[1−q∑W_i h_i(0)],       C(z)=∑_i (∏_{l>i}D_l) W_i T_i(0) ≥ 0.

Here P is a polynomial, while C is a small smooth rational correction. The checker evaluates C and its first derivatives directly using this formula. The zero-based arrays h, gap, Lq store H, 1−H, J respectively. For numerical tightness, it computes M by the recurrence m₀=0, m_i=(1−a_i)m_{i−1}+a_i c_i, with c_i=s+x(1−P_i); m_i is the conditional mean through node i and M=m₅.

## 2. Bernstein and mean-value comparison

Subdivide the initial box. On a subbox X with midpoint b, widths w_i and multidegree n=(7,6,5,4,3,6), let p_k be lower bounds on the normalized Bernstein coefficients of P. Let I_i enclose ∂_i C throughout X and c be a lower bound for C(b). For each tensor index k use the offset d_i(k)=w_i(2k_i−n_i)/(2n_i). It suffices that every k satisfy

    p_k + c + ∑_i inf(I_i d_i(k)) ≥ 0.

Indeed at any z∈X, the segment from b to z stays in X, and the mean value theorem supplies numbers h_i∈I_i with C(z)≥c+∑ h_i(z_i−b_i). Hold that choice fixed for this z. The affine function on the right has normalized Bernstein coefficients c+∑ h_i d_i(k), each bounded below by the test. The basis functions are nonnegative and sum to one, so P(z)+C(z)≥0. This argument does **not** need one affine support plane valid simultaneously for every z. A box is also certified if all p_k≥0, or if min p_k plus a direct interval lower bound for C is nonnegative.

## 3. Arithmetic and replay

The Python generator builds the same polynomial as the coarse bound, at the exact K used here. With R=10⁸, initial interval endpoints l/R and h/R, polynomial degree n and unit-box coordinate t, the normalized Bernstein coefficient of ((l+(h−l)t)/R)^j at index k equals

    [∑_{b≤min(k,j)} binom(n−b,k−b) binom(j,b) l^{j−b}(h−l)^b R^{n−j}]
       / [R^n binom(n,k)].

The generator contracts this formula in each axis with unbounded integers, also dividing out the 10¹³ polynomial scale, and rounds the coefficients down to multiples of 2^−60. The C++20 checker bisects by downward-rounded de Casteljau averages, preserving lower bounds. Input coefficients are checked within ±2⁶⁰; pair sums fit signed 64-bit arithmetic. Both children are visited. An unresolved box may be deferred only if entirely inside the claimed smaller box. The physical grid denominator is 10⁸·2¹⁹; bisection must be exact or the checker aborts.

Intervals for C use endpoints on a 2^−54 grid, signed 128-bit products, downward signed shifts and the corresponding upward offset for products. Denominators must be strictly positive. The lower/upper division endpoint is selected based on numerator sign; for negative lower bounds and positive upper bounds the formulas include the necessary one-unit divisor adjustment before truncation toward zero. The code checks each endpoint within ±450·2⁵⁴<2⁶³. Rational grid endpoints and K are rounded outward. The derivative intervals follow the product and quotient rules; value-only midpoint bounds use the same arithmetic. A factor of 64 converts the bounds to the coefficient grid. The center and individual derivative offsets are each checked to fit ±2⁵⁵ on that grid, so all final sums fit signed 64-bit arithmetic. No floating-point tests are used.

Run the Python and C++ sources on the same 64-bit Linux machine with NumPy and a C++20 compiler supporting signed 128-bit integers. Use assertions. Native-endian int64 data passes directly through the pipe; the consumer checks its length.

    set -o pipefail
    g++ -std=c++20 -O3 -march=native verify_mvt.cpp -o verify_mvt
    OPENBLAS_NUM_THREADS=1 python3 -B verify_mvt.py | ./verify_mvt

The Python source SHA-256 is ce265aff3b17a8b6681a45f42915a1d44e7af0e084fad7c7e5ac5c03973487e4; the C++ source SHA-256 is cb27c09b8ce58475f0b36e10376108e5d91bb0dff758e843f8f97cb9405a4f98. Require both processes to exit successfully and the checker to print

    PASS 34609 depth 80 inner 124 sgn 147 cr 946 af 16088

The 17,305 leaves consist of 124 deferred within the smaller box, 147 certified by the polynomial sign, 946 by the direct correction bound, and 16,088 by the mean-value coefficient test. The polynomial and correction are evaluated only where Q>0, hence all nondeferred leaves satisfy B/L≥K. This proves the claimed strict-sublevel inclusion. ∎
