# Six costs: unconditioned ordered forced-majorant certificate at K = 2367/500

## Statement and relation to seven costs

Consider five positive ordered high-profit levels and a zero-cost node. Write \(0<a_i<1\), \(0<Y_5\le\cdots\le Y_1<1\), \(P_i=\prod_{j\le i}(1-a_j)\), \(P_0=1\), \(q=P_5\), \(s=1-Y_1\), \(R_i=Y_{i+1}/Y_i\), and
\[
 W_i=a_iY_i,\quad D_i=1-Y_i+\sum_{j<i}W_j,\quad Z_i=D_i+W_i,\quad
 d=q^{-1}-1-\sum W_i.
\]
For \(K=2367/500=4.734\), define
\[
 L_0=d,\quad \bar A_0=0,\quad
 L_j=(1-a_j)L_{j-1}+a_jK Z_j,\quad
 \bar A_j=\bar A_{j-1}+a_j(K-L_{j-1}/D_{j+1})\quad(j<5).
\]
**The relaxed score \(q\sum_i W_i(K+\bar A_{i-1}-L_{i-1}/D_i)\) is at most 1.** No activity or clipping is used for this algebraic inequality. Because \(D_{j+1}\ge Z_j\) and \(L_j\ge0\), replacing \(D_{j+1}\) by \(Z_j\) yields a weakly smaller score and gives the exact forced-majorant recursion. This upper bounds the true canonical high score when all high thresholds are active, by the standard ordered forced-posting comparison.

The bound remains valid for any \(0\le K\le2367/500\). The unscaled derivative \(L'_j\) with respect to \(K\) is a convex combination of \(L'_{j-1}\) and \(Z_j\), starting at zero. Since \(Z_j\) is nondecreasing, \(L'_{j-1}\le Z_j\le D_{j+1}\), so every increment of \(\bar A'_j\) is nonnegative. Also \(L'_{i-1}\le D_i\), so each summand's derivative is nonnegative. Lower-support limits with a zero hazard follow by continuity on \(s>0\).

## Polynomial

Let \(k'=2367\), \(u=500\), \(E_i=u q L_i\) and \(D=\prod_i D_i>0\). The polynomial multiplying the score deficit by \(uD\) is
\[
 D\left[B+\sum_i N_i/D_i\right],\qquad
 B=u-q k'\sum_i W_i(1+\sum_{j<i}a_j),
\]
where \(N_1=W_1 E_0\) and \(N_i=W_i E_{i-1}+a_{i-1}E_{i-2}\sum_{\ell\ge i}W_\ell\) for \(i>1\). The recurrence for \(E_j\) follows by multiplying that for \(L_j\) by \(uq\). The variables are \((a_1,\ldots,a_5,s,R_1,\ldots,R_4)\) on the closed unit cube, with \(Y_i=(1-s)\prod_{j<i}R_j\). The certificate certifies the polynomial even on the boundary where the rational score itself may be undefined.

The generator and checker are two minimal changes to six-cost/verify_ordered.py and six-cost/verify_ordered.cpp in Nara3544/bellam-three-cost-welfare commit 97380476d65f0276b0e2b08d167f9cf424da9402. The generator uses \(k',u=2367,500\) rather than \(236953,50000\). The checker sets its deferral flag false for every cell, including the last one. Thus it bounds the surrogate directly without appealing to the six-cost true-score local ascent. The outer proof in six-cost/ORDERED.md gives the polynomial derivation, integer conversion and coverage argument, which are unchanged.

For completeness, convert the powers to normalized tensor Bernstein coefficients using \(\binom{n-j}{k-j}/\binom nk\) on each axis. The source checks the degree tuple and int64 contraction bounds; scaled coefficients are rounded down. For each ratio axis it bisects the current right cell, six cycles in axis order, retaining every left cell and the final right cell. The 25 cells cover the ratio cube. On each ratio cell, each of 720 ratio-index coefficient polynomials is certified in its six remaining variables. Directed dyadic de Casteljau splitting keeps both children and applies the convex-hull sign test. A dimension/index/length/resource or sign failure aborts; no unresolved region is allowed. The existing C++ deferral code is unreachable because its flag is always false.

## Exact replay

Save the paired sources as verify_six_forced.py and verify_six_forced.cpp. Run on Linux with Python 3.10+, NumPy, C++20 with 128-bit integers and OpenMP:

```sh
set -o pipefail
g++ -std=c++20 -O3 -march=native -fopenmp verify_six_forced.cpp -o verify_six_forced
OPENBLAS_NUM_THREADS=1 python3 -B verify_six_forced.py | OMP_NUM_THREADS=4 ./verify_six_forced
```

The observed counts of visited boxes having a negative lower Bernstein coefficient, in stream order, were:

720, 1662, 2360, 3039, 1156, 2372, 3918, 5493, 4682, 6044, 7934, 10517, 10255, 11366, 14156, 18873, 19329, 22069, 29484, 39365, 41949, 46706, 57685, 72470, 89317.

Total 522,921 boxes, maximum depth 40. All 25×720 cases passed, zero deferrals and zero failures. Both pipeline processes exited successfully, with the line `Six-cost relaxed forced majorant globally at most one at K=2367/500.`. Elapsed C++ time 154.78 seconds with four threads. No numerical optima, cached data, or floating-point sign tests are used.
