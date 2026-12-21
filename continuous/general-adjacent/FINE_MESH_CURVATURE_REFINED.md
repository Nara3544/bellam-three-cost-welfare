# All-depth third curvature for a fine hazard mesh

For any finite prefix length \(i\), consider the normalized raw coefficient \(n_i(s)\) of [LAST-SPLIT (2)](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/continuous/rate/LAST-SPLIT.md). If
\[
 r\ge1/50,\qquad L=\sum_{j\le i}a_j\le4/5,\qquad
 0\le a_j\le\epsilon=1/750,\qquad 0\le s\le2\epsilon,
 \qquad 0\le D\le r ,
\]
then \(n_i'''(s)\ge0\), strictly if \(L+D>0\). No sorting, bound on the number of hazards, numerical interval subdivision, or lower activation threshold on \(D\) is needed. The maximum hazard/argument restrictions are essential to the scope as stated. This does not make any existing large-support global-minimizer theorem effective by itself.

## 1. Exact normalized jet and the affine endpoint reduction

Use \(Q=r+L+s\). For each child \(j\) let its earlier prefix sum be \(p_j=\sum_{\ell<j}a_\ell\) (the sum **before** rank \(j\) in this note), attenuation \(h_j=a_j\prod_{\ell>j}(1-a_\ell)\), coordinate \(s_j=h_j(1-s)\), denominator \(V_j=r+p_j+s_j\), and incoming gain \(g_j=a_j-s_j\). Put \(q_j=g_j/Q,\ m_j=h_j-q_j,\ \lambda_j=Qh_j/V_j\). Every child remains in the asserted domain since \(s_j\le\epsilon\).

Let \(B_{i,k}=Q^k n_i^{(k)}(s)/k!\), evaluating child jet \(B_{j-1,k}\) at \(s_j\) with its own normalizer \(V_j\). The exact cubic coefficient under \(s\mapsto s+Q\eta\) is
\[
 B_{i,3}=\frac DQ+\sum_j\left[
 m_j(B_{j-1,0}+\lambda_j B_{j-1,1}+\lambda_j^2 B_{j-1,2})
      -q_j\lambda_j^3B_{j-1,3}\right].                            \tag{1}
\]
This follows by expanding each \((q_j+h_j\eta)n_{j-1}(s_j-V_j\lambda_j\eta)/(1+\eta)\). The recurrence is affine in \(D\), derivatives included. Therefore it suffices to prove (1) nonnegative at \(D=0\) and \(D=r\).

Throughout the descendants, \(q_j\le a_j\) by \(g_j\le a_j(L+s)\), and \(\lambda_j\le[1+(L+s)/r]a_j<1/18\) by the explicit small hazard cap. Thus \(|m_j|\le a_j\). The old coefficient bound \(0\le B_{j-1,0}\le1+p_j\le9/5\) and induction on rank yield
\[
      |B_{i,k}|\le3\qquad(1\le k\le3)
\]
uniformly for all \(D\in[0,r]\): each \(q_j+h_j\eta\) divided by \(1+\eta\) has all coefficient magnitudes \(\le a_j\), and the total magnitude, plus the base at most 1, is at most \(1+(4/5)[9/5+3(1/18+1/18^2+1/18^3)]<3\). In particular, the absolute cost of all nonconstant child-jet terms in (1), after multiplication by \(Q\), is bounded by
\[
 3Q\sum_j a_j(\lambda_j+\lambda_j^2+\lambda_j^3)
 \le \frac{9}{50}\,QL .                                             \tag{2}
\]

## 2. A constant-term lower bound that does not need each \(m_j\) positive

Let \(P=\prod_{\ell>j}(1-a_\ell)\) for the suffix after rank \(j\) in the next expression. One has exactly
\[
  Q m_j=a_j[P(1+r+L)-1]\ge a_j[r(1-L)-L^2] .
\]
This implies \((-Qm_j)^+\le a_jL^2\); it does **not** say \(m_j\ge0\) for every early child.

The recurrence and the telescoping bounds in LAST-SPLIT also give
\[
 1-D/V_j\le B_{j-1,0}\le 1-D/V_j+p_j .
\]
Write \(E_j=B_{j-1,0}-(1-D/V_j)\in[0,p_j]\). Define \(H_*=\sum h_j=1-\prod(1-a_j)\), and
\[
   T=(1+r+L)H_*-L,\qquad U=\sum_j\frac{Qm_j}{V_j}.
\]
Summing \(Qm_j B_{j-1,0}\) gives a lower bound \(T-DU-L^4/2\), since the total debit from \((-Qm_j)^+p_j\) is at most \(L^2\sum_j a_jp_j\le L^4/2\). Moreover
\[
 Q m_j
 = h_j\left(1+r+L-\frac1P\right)
 \le h_j(r+p_j+a_j)
 = h_j\,(V_j+g_j).
\]
Indeed \(1/P\ge1+\sum_{\ell>j}a_\ell\) by expanding the inverse survival. Hence
\[
 U\le \sum_j h_j+\sum_j\frac{h_jg_j}{V_j}
    \le L\big[1+\epsilon (L+s)/r\big]
    \le\frac{53}{50}L.                                           \tag{3}
\]
Possible negative \(m_j\) only improve this upper bound. Since \(H_*\ge1-e^{-L}\ge L-L^2/2+L^3/6-L^4/24\),
\[
 T-\frac{L^4}{2}
 \ge rL\left(1-\frac L2+\frac{L^2}6-\frac{L^3}{24}\right)
    +L^2\left(\frac12-\frac L3-\frac{3L^2}{8}-\frac{L^3}{24}\right).     \tag{4}
\]

## 3. Explicit final inequalities

For \(L\le4/5\), the first bracket of (4) is positive; the second bracket can be negative at \(4/5\). This coarse estimate alone does not suffice. Improve the preceding \(E_j\)-debit by using the **actual remaining suffix length** \(M_j=L-p_j-a_j\):
\[
 (-Qm_j)^+
 \le a_j[(1+r+L)M_j-r-L]^+
 \le a_j[(1+L)M_j-L]^+
 \le a_j(L^2-(1+L)p_j)^+.
\]
Thus \(p_j(-Qm_j)^+\le a_j L^4/[4(1+L)]\) by maximizing the concave quadratic in \(p_j\ge0\). Replace the old \(L^4/2\) debit with the exact improvement \(L^5/[4(1+L)]\). The resulting second bracket is
\[
 \frac12-\frac L3+\frac{L^2}8-\frac{L^3}{24}-\frac{L^3}{4(1+L)}
 \ge\frac12-\frac L3-\frac{L^3}{24}
 \ge\frac{53}{250}>\frac15.
\]
The first inequality uses \(L^2/8-L^3/[4(1+L)]=L^2(1-L)/[8(1+L)]\ge0\). We can use only \(1-L/2\ge3/5\) in the first bracket, because the remaining two terms are nonnegative together. Combining the new debit, (1), (3), and (2) yields
\[
 Q B_{i,3}
 \ge D\left(1-\frac{53}{50}L\right)
   +L\left[\frac35r+\frac15L-\frac9{50}(r+L+s)\right].
\]
The \(D\) coefficient is positive because \(L\le4/5\). The bracket is positive: its \(r\) coefficient is \(21/50\), its \(L\) coefficient \(1/50\), and the \(s\) debit is at most \((9/50)/375<(21/50)/50\). Thus \(B_{i,3}>0\) unless \(L=D=0\). For \(L=D=0\) the raw function is the constant one. This proves the theorem directly for every \(D\in[0,r]\) (the affine reduction was optional).

## Consequence

If all hazards of an activated diagonal are at most \(1/750\), total at most \(79/100\) and \(r\ge1/50\), the virtual coordinate \(B=u+(1-u)v\) in GENERAL_ADJACENT is at most \(1/375\), so this curvature lemma supplies its only lower-prefix shape hypothesis. At an interior optimizing diagonal with own odds at most \(91/20\), sort from the highest pair downward: the last pair uses the last-pair lemma, and every subsequent tested pair has an already strictly ordered higher rank larger than \(v\). For strict swaps the same scalar assumptions are enough. For interior tie slopes, the conclusion requires the fine maximum to hold with slack for the two perturbed hazards, or a curvature theorem on the needed one-sided neighborhood. This is not a replacement for acquiring such fine-mesh and scale hypotheses in a concrete global model at a specified support.
