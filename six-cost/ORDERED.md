# Six costs: localization for the active, ordered high test

**Scope.** This note proves the reduction for the branch with all high thresholds active and no skipped node; inactivity and bypasses require separate arguments. No global diagonal-optimality assertion is used here.

Let 0<K≤K₊=k′/t=236953/50000. Normalize the tested high value to one and take seller minimum zero. There are m=5 positive costs c_i<1 with masses f_i and cumulative masses F_i. Put a_i=f_i/F_i, P_i=∏_{j≤i}(1−a_j), P₀=1, q=P_m. Seller mass at zero is q, F_i=q/P_i, and f_i=q a_i/P_i. Set

    Y_i=(1−c_i)/P_i,  W_i=a_iY_i,  U_i=1−P_{i−1}Y_i,
    D_i=1−Y_i+Σ_{j<i}W_j,   Z_i=D_i+W_i,
    M=1−q(1+Σ W_i),  d=M/q.

The true normalized canonical prefix is n=N/λ, λ=1/(1+K). Assume Y₁≥⋯≥Y_m>0 and that all high thresholds contribute. By the high block comparison the threshold for each i is U_i, with s=U₁>0, c_{i−1}≤U_i<c_i and K s>d. In particular Y₁=1−s<1. Set R_i=Y_{i+1}/Y_i for 1≤i<m. We will show that

    q Σ W_i n(U_i) > 1

is possible only in the region

    a₁ ∈ [3/64,1/8],  a₂,…,a₅ ∈ [1/16,3/16],  s ∈ [1/16,1/8],
    R₁,…,R₄ ∈ [63/64,1].                                                    (A)

The conclusion merely localizes strict violations.

## 1. Two-state majorant

Define e(v)=Σ f_j(v−c_j)⁺/q including the cost-zero term. Then e(U_i)=D_i, e(c_i)=Z_i and D_{i+1}≥Z_i. Work at K₊. Replace each low cutoff in the raw canonical equation by its own cost and recurse **without clipping**:

    h(v)=K₊+[Σ_{0<c_i<v} f_i (v−c_i)h(c_i)/q−d]/e(v).

On each cost step [c_j,c_{j+1}] for positive v this has the form h(v)=K₊+A_j−L_j/e(v), where

    A₀=0,   L₀=d,
    A_j=A_{j−1}+a_j(K₊−L_{j−1}/Z_j),
    L_j=(1−a_j)L_{j−1}+a_j K₊ Z_j.

Indeed the numerator-to-denominator slope ratio is A_j=(1−a_j)A_{j−1}+a_j h(c_j), and continuity at c_j gives L_j−L_{j−1}=Z_j(A_j−A_{j−1}). Since every L_j>0, h is strictly increasing. Moreover h(s)=K₊−d/s>0, so all h(c_i)>0. Thus at each positive node, even the true nonnegative running maximum n(c_i) at K≤K₊ is bounded above by h(c_i): inductively each true low coefficient n(θ_j(v))≤n(c_j)≤h(c_j), and h is increasing. The same argument gives n(U_i)≤h(U_i).

Now replace A_j by a larger state Ȧ_j with Ȧ₀=0 and

    Ȧ_j−Ȧ_{j−1}=a_j(K₊−L_{j−1}/D_{j+1})  for j<m.

Keep all L_j **unchanged**. Since D_{j+1}≥Z_j and L_{j−1}>0, Ȧ_j≥A_j. We obtain the upper score

    q Σ W_i n(U_i) ≤ q Σ W_i [K₊+Ȧ_{i−1}−L_{i−1}/D_i].                        (1)

This step reduces the distinct denominators from up to nine to five and is tight for the forced majorant when all Y_i coincide. It does not assert that forced posting is sharp.

## 2. Polynomial certificate

Subtract the right side of (1) from 1 and multiply by t. The resulting expression is

    B + Σ N_i/D_i,
    B = t − q k′ Σ_i W_i(1+Σ_{j<i}a_j),
    N₁=t q W₁ L₀,
    N_i=t q [W_i L_{i−1} + L_{i−2} a_{i−1} Σ_{l≥i}W_l]   for i>1.

The generator builds (∏D_i)(B+Σ N_i/D_i), a polynomial on the closed cube in the ten variables (a₁,…,a₅,s,R₁,…,R₄), in that order. During construction its variable L represents t q L_j, using L=tM initially; the recurrence keeps this scaled quantity polynomial. Deleting denominators is valid for every physical point, since D_i≥s>0. The polynomial has 129,613 monomials, multidegree (7,6,5,4,3,6,5,5,4,3), and 33,868,800 coefficients in its full tensor Bernstein representation.

In one variable of degree n a power x^j contributes binom(n−j,k−j) to coefficient k≥j in the basis x^k(1−x)^{n−k}. Divide each coefficient by binom(n,k) for the normalized Bernstein basis. The generator constructs the power coefficients with unbounded Python integers. It verifies an absolute-sum upper bound below 2^63 before every NumPy int64 matrix contraction, so even intermediate sums fit. The product of the binomial divisors fits in 64 bits by the displayed degree vector. For an unnormalized coefficient X and its positive divisor d₀, take the common positive integer scale u from the generator and compute

    floor(u X/d₀) = floor(X/d₀) u + floor(u (X mod d₀)/d₀).

The first summand has absolute value at most 2^60, the numerator of the second is at most 2^61. Every subsequent de Casteljau split takes the floor of the mean of two integers, hence preserves lower bounds by convexity. The C++20 signed shift rounds toward negative infinity. The C++ checker rejects input of magnitude above 2^61, so all pair sums and heuristic score sums fit signed 64-bit integers.

The generator bisects each ratio in increasing order six times, always applying the next cut to the current rightmost child and outputting every left child, followed by the final right child. These 25 cells cover the ratio cube; only the last has all ratios in [63/64,1]. In each cell, fix each of the 720 Bernstein index tuples in those four axes and certify its remaining six-variable polynomial. The C++ checker keeps both children of every split, uses an exact dyadic grid of size 2^24, and fails rather than asserting a sign at a resource limit. Its early exit when both child tensors are nonnegative is a test of both children. Only in the final ratio cell are boxes contained **entirely** in (A) allowed to remain unsigned. Each index may use a different subdivision, because at every fixed point outside (A) all coefficient polynomials are certified nonnegative and each ratio Bernstein basis function is nonnegative. This suffices for (1) there.

## 3. Replay

Use a 64-bit Linux machine with Python 3.10+, NumPy and a C++20 compiler with OpenMP. Pipe the generator directly to the matching checker on the same host; the stream uses native-endian signed int64 and need not be stored. The checker rejects incomplete streams, count/size mismatches and trailing data. A typical command sequence is

    set -o pipefail
    g++ -std=c++20 -O3 -march=native -fopenmp verify_ordered.cpp -o verify_ordered
    OPENBLAS_NUM_THREADS=1 python3 verify_ordered.py | OMP_NUM_THREADS=4 ./verify_ordered

A valid run must have both processes exit successfully and the checker must print the final pass line. The proof uses no floating-point sign decisions, no external numerical input and no cached monomial or certificate files.

The full run checks all 25×720 coefficient-polynomial cases. Counts of visited boxes with at least one negative lower Bernstein coefficient (including deferred boxes), in stream order:

    720, 1668, 2377, 3077, 1164, 2401, 3946, 5553, 4697, 6075, 7998, 10621, 10373, 11469, 14379, 19415, 19870, 22766, 30591, 41239, 44105, 49235, 61195, 78078, 97052.

Total 550064 such boxes, maximum depth 38. No failures. All 358 deferred boxes lie inside (A) and belong to the last ratio cell. Each such box is a leaf of the subdivision for one coefficient polynomial; this count does not assert that their projections are disjoint. The reference run took about 225 s with four threads. ∎
