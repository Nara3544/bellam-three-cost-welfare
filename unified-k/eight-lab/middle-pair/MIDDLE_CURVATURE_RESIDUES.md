# Positive third coordinate derivative for the middle-pair swap

This is the standalone curvature premise of MIDDLE_PAIR §2. It is proved by three small reproducible interval covers of rational residue bounds. Nothing in this note asserts an eight-cost welfare lower bound.

## 1. Domain and claim

Let \(0\le a_1\le a_2\le a_3\le3/10\), \(L=\sum_i a_i\), and \(19/1000\le r\le15/64\). Let \(0\le s\le51/100\), \(L+s\le403/512\). The auxiliary four-hazard prefix \((a_1,a_2,a_3,s)\) must satisfy
\[
d_{\rm pref}:=(1+r)\left[\frac1{(1-s)\prod_i(1-a_i)}-1\right]-(L+s)\ \le\ \frac{204903}{45097}r.
\]
For all \(D\in[0,r]\), the raw coefficient \(n_i(s)\) is defined for each common prefix of length \(i\le3\) by LAST-SPLIT (2):
\[
(e_i+s)n_i(s)= e_i+s-D+\sum_{j=0}^{i-1}(a_{j+1}-h_j(1-s))n_j(h_j(1-s)),
\quad
e_i=r+\sum_{m=1}^i a_m,\quad h_j=a_{j+1}\prod_{m=j+2}^i(1-a_m).
\]
Claim: \(n_3'''(s)>0\) when \(L+D>0\), and \(n_3'''(s)\ge0\) always on this domain. In the middle-pair application, \(s\in[0,J_u]\) and the necessary prefix condition holds all the way through \(J_u\) by the virtual extension argument in MIDDLE_PAIR §2: first fill to exactly the original total \(d\), then remove the positive final filler and decrease \(J_u\) down to \(s\). Use the actual odds \(K<204903/45097\) for the hypothetical sub-milestone minimizer; the larger cap \(91/20\) used only in UNIFORM is not sufficient by itself to invoke this interval certificate.

## 2. Signs and magnitudes of the poles

Write \(e=e_i\) and \(L_i=e-r\). The recurrence is a finite sum of simple resolvents, with one term per strictly descending path including the empty path:
\[
n_i(s)=1+L_i-\sum_{\text{paths }p}\frac{\rho_p}{1-\ell_p s}.                           \tag{1}
\]
It is permissible to keep equal poles in separate summands. For the new root (empty path) \(\ell_0=-1/e\) and \(\rho_0=R_i/e\), where evaluation at \(s=-e\) after removing the root denominator gives
\[
R_i=D+\sum_{j<i}[h_j(1+e)-a_{j+1}]n_j(h_j(1+e)).                                   \tag{2}
\]
For each child term \((\rho,\ell)\) the transformed quantities are
\[
\ell'=-\frac{h_j\ell}{1-h_j\ell},\qquad
\rho'=\frac{\rho(1-a_{j+1}\ell)h_j}
{(1-h_j\ell)[1-(1+e)h_j\ell]}.                                                       \tag{3}
\]
These identities follow by decomposing \(-\rho[a_{j+1}-h_j(1-s)]/[(e+s)(1-\ell h_j(1-s))]\) into terms of the two displayed denominators. The root term from all such additions is already captured by (2); evaluating at \(-e\) is legal because \(1-(1+e)h_j\ell>0\) as below. The constant in (1) is \(1+\sum_{j<i} h_j(1+L_j)=1+L_i\), using the telescoping identity in LAST-SPLIT (3) (or matching the leading terms as \(s\to\infty\) in this rational representation). If a zero hazard gives \(h_j=0\), its new residue is zero; the formulas still hold. The \(i=0\) base is \(R_0=D\), \(\ell_0=-1/r\), \(\rho_0=D/r\).

Each nonroot positive slope lies below 1: if \(\ell<0\) then \(0\le\ell'=h_j|\ell|/(1+h_j|\ell|)<1\), and if \(0<\ell<1\) the new magnitude is at most \(3/7\) and the sign switches to negative. Thus \(1-h_j\ell>0\) and \(1-(1+e)h_j\ell>0\) since \(h_j\le .3\), \(e\le403/512+15/64<1.022\), and \(\ell<1\) for every positive pole. Also \(1-a_{j+1}\ell>0\); all multipliers in (3) are nonnegative.

It remains to verify root residue signs. The bounds \(1-D/(e_j+x)\le n_j(x)\le1+L_j\) from LAST-SPLIT apply at all the inputs in (2) as \(0\le h_j(1+e)<.607<1\). For prefixes of length at most two, the following simple bounds hold:
\[
D\le R_i\le D+e_i L_i\qquad (0\le i\le2).                                          \tag{4}
\]
For one hazard \(a\), the sole offset is \(e_i a\ge0\) and its child \(n_0\) lies between zero and one. For two hazards \(a,b\), the offsets are \(a[(1+e)(1-b)-1]\) and \(be\). If both are nonnegative, their upper weighted sum with weights \(1,1+a\) equals \(e(a+b)-ab\). If the first is negative, dropping it for an upper bound leaves \(be(1+a)\le e(a+b)\). For the lower bound only the negative case needs treatment: the first offset is at least \(-ab\) and its child is at most 1. The last contribution is at least \(be[1-r/(r+a+b(1+e))]\ge b(a+b)\), since \(r+a+b(1+e)\ge e\). This offsets \(-ab\). These arguments include zeros.

For the full prefix, the first interval cover below proves
\[
R_3\ge (2/5)(D+eL).                                                                 \tag{5}
\]
Each summand of (1) has a nonnegative residue by (3)–(5). Thus at the third derivative, all negative poles (paths of even length, including the empty one) are favorable. Only the three single-edge paths and the one three-edge path are adverse.

## 3. Three exact covers

The lower test for \(R_3\) is needed on the sorted prefix with \(d_{\rm pref}\le K_{\rm cap}r\) at \(s=0\). This is a necessary condition because appending or increasing the fourth hazard raises \(d_{\rm pref}\). Use (2) and the independent LAST-SPLIT lower and upper bounds on its children, forming intervals for the signed products without assuming the signs of the offsets. The certificate checks both \(D=0\) and \(D=r\), since \(R_3\) is affine in \(D\) by induction in LAST-SPLIT (2). For the small-sum leaves \(L\le1/250\) there is no endpoint cancellation: each offset is at least
\[
a_{j+1}[(1+e)(1-L)-1]=a_{j+1}[e(1-L)-L]\ \ge(39/50)e\,a_{j+1},
\]
since \(e\ge19/1000\) and \(1-L-L/e\ge 1-1/250-4/19>39/50\). At \(D=0\), \(n_j\ge1\). At \(D=r\), positivity gives \(R_3\ge r\ge (2/5)(r+eL)\), e.g. \(eL\le(15/64+1/250)/250<19/1000\le r\). The ratio bound (5) follows on every covered leaf.

For direct paths, write \(q_j=e_j+h_j(1-s)\), \(c_j=e_j+h_j(1+e)\) and \(\lambda_j=h_j(e+s)/q_j\). Formula (3) with child root \((R_j/e_j,-1/e_j)\) makes this adverse third-derivative magnitude divided by \(6/(e+s)^4\) equal to \(R_j\lambda_j^4(e_j+a_{j+1})/c_j\). The exact cover checks
\[
\sum_{j=0}^2\lambda_j^4(e_j+a_{j+1})/c_j\le 8/25.                                    \tag{6}
\]
As \(R_j\le D+e_jL_j\le D+eL\), the whole direct debit is at most \(4R_3/5\) in the same units.

For the deep path, start from \((\rho,\ell)=(D/r,-1/r)\) and apply (3) consecutively at ranks \(1,2,3\), each with \(h_j=a_{j+1}\) as the path crosses no skipped ranks. The third cover checks the resulting adverse third derivative divided by \(6D/(e+s)^4\) is at most \(1/100\). This normalization merely factors the explicit \(D/r\), so holds by continuity also when \(D=0\). By (5) this debit is at most \(R_3/40\).

The empty path contributes exactly \(6R_3/(e+s)^4\). Other favorable paths can be discarded. Subtracting the two debits gives the explicit robust bound
\[
n_3'''(s)\ge\frac{7}{40}\frac{6R_3}{(e+s)^4}\ge0.
\]
Strictness is from (5) whenever \(L+D>0\).

## 4. Reproduce

Run `python3 -B verify_middle_residue.py` with assertions enabled, using only standard Python. The interval endpoints lie on a \(2^{-48}\) grid and each basic operation is rounded outwards with integer floor/ceiling. Begin at the complete Cartesian closed box. A region outside order/sum is rejected only by disjoint exact interval inequalities; a region outside activation uses the lower bound for \(d_{\rm pref}\) and the upper bound for \(K_{\rm cap}r\). Test intervals with possible nonpositive denominators are bisected, not accepted. Unresolved depth or mesh causes failure. Otherwise split a widest axis into two closed children whose union is the parent. All mathematical points are covered, including physical zeros and ties.

Observed triples (outside leaves, proved leaves, splits) are \((6593,17378,23970)\) for the root, \((14120,14714,28833)\) for the direct paths, and \((1007,2114,3120)\) for the deep path. Separately 300 exact rational evaluation points verify (1) and the third derivative margin; those evaluations are regression tests, not the universal proof.