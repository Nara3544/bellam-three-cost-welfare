# A reusable first-hazard exact convex projection at fixed tilted scale

This geometry isolates the first hazard in every finite diagonal threshold-tree family, independently of root cap and activation. It is a shape/decision reduction, not a lower bound or an unrestricted welfare claim.

Fix suffix hazards \(a_2,\ldots,a_m\), their total \(L\), inverse survival \(Q_0\), and a positive tilted scale \(R=r+u\) with \(u=a_1\). Use the formulas of FAMILY-INTERIOR §2:
\[
 C(u)=\frac{(1+R-u)Q_0}{1-u},\quad d(u)=C(u)-(1+R+L),\quad
 H(u)=H_0+u\sum_i\frac{c_i}{R-u\ell_i},\quad G(u)=G_0+uJ .
\]
Here \(c_i,\ell_i\ge0\) are constants, \(\ell_i\le1\), \(J=\sum_i c_i\), and the root gives \(c_0=\ell_0=1\). In particular the valid interval is \(0\le u<\min(1,R)\). The empty suffix is allowed. Put \(F_K=C+dH-KG\).

## Convexity and tangent comparison

\[
F_K''=C''(1+H)+2C'H'+dH''>0 .
\]
Indeed \(C'=RQ_0/(1-u)^2>0\), \(C''=2RQ_0/(1-u)^3>0\), \(H'>0\), \(H''>0\), and \(d\ge0\) on the entire physical interval, including a zero boundary hazard. All higher derivatives of \(F_K\) of order at least two are strictly positive too: every derivative of \(C\) of positive order and of \(H\) of positive order is nonnegative. Use Leibniz on \(dH\) noting \(d^{(j)}=C^{(j)}\) for \(j\ge1\), and \(G^{(j)}=0\) for \(j\ge2\).

Since $R>0$, the residual goes to positive infinity at the right end, even for an empty suffix. If \(R<1\), the root term \(u/(R-u)\) diverges and \(d(u)\) has a strictly positive limit at \(u=R\) (at \(r=0\), at least one hazard remains \(R>0\)). If \(R\ge1\), \(C\) diverges as \(u\to1\); since \(dH\ge0\) and \(G\) is bounded, \(F_K\) diverges. Thus the minimum on \([0,\min(1,R))\) is at \(u=0\) if \(F_K'(0)\ge0\) and otherwise at the unique root of \(F_K'\). This applies to every \(K>0\) without activation. If the section is truncated to a physical closed subinterval, the same characterization uses its endpoints.

For rational \(R\), suffix and \(K\), root isolation is by an explicit single rational denominator:
\[
F_K'(u)= C'(u)(1+H(u))+d(u)\sum_i\frac{R c_i}{(R-u\ell_i)^2}-KJ.
\]
A positive common denominator is \((1-u)^2\prod_{\ell_i>0}(R-u\ell_i)^2\). This eliminates one rational coordinate exactly by a single monotone sign change rather than multiple roots. Coincident old node prices cause no issue: factors can be grouped.

For \(G>0\) and \(\kappa(u)=(C+dH)/G\), its derivative numerator \(G^2\kappa'=G(C+dH)'-J(C+dH)\) is strictly increasing, because its derivative is \(G(C+dH)''>0\). Accordingly the odds themselves also decrease then increase, or increase throughout, with strict second derivative at an interior stationary point. If the suffix is empty, at \(u=0\) the odds are undefined because \(G=0\); the derivative numerator tends to the negative limit \(-J[C(0)+d(0)H(0)]\) and the odds diverge at both ends, so their minimum is uniquely interior. The finite residual is still continuous at \(0\) and obeys the same boundary derivative criterion. In either case the positivity-gap characterization for a fixed comparison \(K\) is unconditional in the equal-profit family.

The physical slope lower bounds from the first leaf are \(\frac12F_K''\ge RQ_0(1+H_0)+Q_0+d_0/R^2\) with \(d_0=C(0)-(1+R+L)\). They can be improved locally by taking \(C', d, H'\) at the left endpoint of the tested interval, since all are nondecreasing. To verify a pointwise interval margin from a rational anchor \(t\), if \(F_K''\ge c>0\) uniformly on the interval, then the residual is at least \(F_K(t)-[F_K'(t)]^2/(2c)\) by completing the square. These are exactly scalar operations and facilitate coupling with the last-hazard or top-merged projection under additional joint convexity bounds.

## Compatibility

Keeping \(R=r+u\) rather than physical \(r\) is essential for the exact affine \(G\) and positive-resolvent \(H\) identities. At fixed suffix and \(R\), both the comparison activation requirement \(d(u)\le K(R-u)\) and any total-sum, radial or sorted-first constraint cut down to intervals: \(d(u)+Ku-KR\) is strictly increasing. This eliminates the first coordinate equally for a global sublevel candidate or a restricted active section. By contrast, one cannot compose three separate one-coordinate uniqueness facts at fixed \(r\), fixed \(R\), and fixed top merge to get joint uniqueness; compatible coordinates or a joint Hessian proof are genuinely needed. This distinction is proved for the special 8-cost joint first/top and first/split superslices in the adjacent notes, and is not asserted for arbitrary \(m\) without further uniform estimates.

## Replay

Run `python3 -B verify_first_projection.py`. The standard-library Fraction run checks 240 exact source-tree/insertion matches, tangent inequalities, and derivative monotonicity witnesses over one to eight hazards (including empty suffix, and $R<1$ and $R>1$). It also checks that exact rational bisection brackets 23 interior comparison-residual stationary points, and separately verifies 9 boundary dispositions. These are arithmetic regressions, not the proof of uniform convexity.
