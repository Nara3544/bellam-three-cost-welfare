# Cubic-coordinate curvature for four lower hazards

Let \(0\le a_1\le\cdots\le a_4\le3/10\), \(p_i=\sum_{j\le i}a_j\), \(1/50\le r\le113/500\), and \(0\le s\le51/100\). Suppose \(p_4+s\le79/100\). Put
\[
K_{\rm w,9}=44814591370690667/10^{16},\quad
d_{\rm aux}(s)=(1+r)[((1-s)\prod_{j=1}^4(1-a_j))^{-1}-1]-(p_4+s).
\]
If \(0\le D\le r\) and \(d_{\rm aux}(s)\le K_{\rm w,9}D\), the normalized raw coefficient \(n_4(s)\) of [LAST-SPLIT (2)](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/continuous/rate/LAST-SPLIT.md) satisfies \(n_4'''(s)\ge0\), differentiating with \(D,r,a\) fixed. The same conclusion follows with any of zero through three sorted lower hazards by padding zeros at the beginning; zero-rank edges add zero, preceding sums and survival products for the genuine ranks are unchanged, and the phantom hazards add neither sum nor normalized mean.

This extends the three-lower-hazard [original curvature method](https://github.com/Nara3544/bellam-three-cost-welfare/blob/5b0824724fc730a4d0c5541500675f57b5a1da03/unified-k/eight-lab/middle-pair/MIDDLE_PAIR.md) to a full argument range \(s\le.51\) within the proposed nine-cost witness-level domain. It is a curvature lemma only, not an adjacent-pair ordering result or a complete diagonal proof. The condition \(D\ge d_{\rm aux}(s)/K_{\rm w,9}\) must be checked from the real candidate by whatever extension invokes the lemma.

## Exact normalized jet

Write \(Q_i=r+p_i+s\), \(h_j=a_j\prod_{j<l\le i}(1-a_l)\), \(g_j=a_j-h_j(1-s)\), and \(s_j=h_j(1-s)\). The child normalization at \(s_j\) is \(Q_{\rm ch}=r+p_{j-1}+s_j\). Under change \(s\mapsto s+Q_i\eta\), the normalized child increment is \(-\lambda\eta\), with \(\lambda=Q_i h_j/Q_{\rm ch}\). At order three the exact jet comes from
\[
 n_i(s+Q_i\eta)=1-\frac{D/Q_i}{1+\eta}
  +\sum_j\frac{g_j/Q_i+h_j\eta}{1+\eta}
       n_{j-1}(s_j-Q_{\rm ch}\lambda\eta).
\]
The coefficients are \(B_{i,j}=Q_i^j n_i^{(j)}(s)/j!\): the interval recurrence keeps those coefficients through degree three without numerical differentiation. It evaluates **both** \(n_4\) endpoint jets for every mixed box, at constant \(D_{\rm lo}\) from the lower auxiliary mean and \(D_{\rm hi}=r_{\rm box,hi}\). For a real point its \(D\) is in that entire interval; \(n_i\) and all its coordinate derivatives are affine in \(D\) by the exact recurrence, so these two endpoint signs suffice. These endpoint derivatives need no activation at the enclosing artificial endpoint itself.

The checker's primitive \(\max(0,1-h(1-s))\) at a nonnegative gain is applied to the **value enclosure** only. It is not differentiated, because the fixed smooth rational recurrence uses the algebraic \(g_j\). Child coordinates obey \(s_j\in[0,a_j]\); every true interval denominator is positive. The candidate box contracts using sorted prefixes and the total upper sum. For rounded lower hazard endpoints use \(d_{\rm aux}(s)\) monotone in each hazard and in \(r\); at a fixed lower hazard vector the expression \(d_{\rm aux}(s)-K_{\rm w,9}r\) is affine in \(r\), so endpoints suffice for an activation rejection. Every dyadic lower mean is rounded down, the upper threshold in the activation rejection rounded up, and the total cap is rounded up (it is not exactly dyadic). The use of constant \(D\) endpoints does not assume its dependency on the physical \(r\) is differentiable.

## Tiny gate for every prefix length at most four

If \(s\le\epsilon=1/1000\) and every hazard is at most \(\epsilon\), no lower bound on \(D\) besides zero is needed. For each child,
\[
 0\le\lambda\le(1+5\epsilon/r)\epsilon\le1/800,\qquad
 0\le q=g_j/Q_i\le a_j/5,\qquad
 h_j-q\ge a_j[(1-\epsilon)^3-1/5]\ge (79/100)a_j .
\]
Indeed \(Q_i\le r+5\epsilon\), \(Q_{\rm ch}\ge r\), and
\(g_j\le a_j[1-(1-\epsilon)^4]\le4\epsilon a_j\).
For physical arguments \(0\le B_{i,0}\le1+4\epsilon\) by the old raw-score bounds \([1-D/(r+p_i+s),1+p_i]\). At orders \(1,2,3\), the contribution to any coefficient from one child has absolute bound at most \(h_j(1+4\epsilon+2(\lambda+\lambda^2+\lambda^3))\) if the lower child coefficients have absolute value at most 2. This follows from the expansion of \((q+h_j\eta)/(1+\eta)\), whose coefficients have absolute value at most \(h_j\), and the bound \(\lambda\le1/800\). Adding the base coefficients \(\pm D/Q_i\) yields a bound \(1+4\epsilon(101/100)<2\) for the higher orders, by descending induction through the finite prefix.

The cubic child contribution is
\[
  (h_j-q)\sum_{\nu=0}^2\lambda^\nu B_{j-1,\nu}-q\lambda^3B_{j-1,3}.
\]
At \(D=0\) every \(B_{j-1,0}\ge1\); \(1-2(\lambda+\lambda^2)>99/100\), so each child contribution is nonnegative. At \(D=r\), its negative part is at most \(2a_j(\lambda+\lambda^2+\lambda^3)<(3/1000)a_j\), while the parent baseline \(D/Q_i\ge4/5\) dominates their sum. Nonnegativity for intermediate \(D\) follows from affinity as above. The base prefix \(i=0\) has normalized cubic coefficient \(D/Q_0\ge0\), including the degenerate equality case.

## Replay

    g++ -std=c++17 -O3 verify_nine_middle_curvature.cpp -o verify_nine_middle_curvature
    ./verify_nine_middle_curvature

Outward signed dyadic grid \(2^{-44}\) with checked narrowing to signed 64-bit after 128-bit arithmetic. Expected: 65 geometry exclusions, 5,033 activation exclusions, 512 analytic tiny leaves, 64,299 positive directed interval leaves, 69,908 internal splits, max depth 58. Both closed children are visited. No unresolved, overflow or heuristic guard counts as proof. Application to a nine-cost exchange, if obtained, must independently prove the auxiliary mean comparison and aggregate higher-prefix effect.
