# Stronger nonlinear inactive-prefix leakage gates

Use the [frozen attaining-tree setting and notation](PREFIX_LEAKAGE.md), with \(b=c_\ell\), \(\mu=\sum_{i\le\ell}(f_i/F)c_i\), \(h=d/(KQ)<c_1\), \(B=L(b)\), \(A=KB-d>0\), and \(H_p=H-W\). Each edge \(e\) below is a **retained first transition** from a live parent into the inactive prefix. Its parent weight is \(w_e\), rank \(i=i(e)\), normalized gain \(g_e>0\), selected child \(u_e\), and total descendant subtree weight \(H_e\). Let \(J_0\) be the associated transition score, \(z_0=\sum_e w_e g_e\) its gain, and \(U=(C+dW-KG^+)_{+}\). At actual odds \(J_0\ge U\); any \(N\ge n(b)>0\) gives \(z_0\ge z=U/N\). Below \(U>0\); for \(U=0\) the weaker \(AH_p\ge0\) suffices.

Every selected nonroot value lies above \(h\): choose the minimum selected value and use its positive frozen leaf equation, since all retained edges strictly decrease values. Below \(c_1\), \(L(v)=Qv\) and \(L(h)=d/K\); thus \(KL(u)-d>0\) and \(u>h\) are equivalent here and imply the same positivity for larger selected values. The existing [inactive transfer](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/wave3/teamB_localization/INACTIVE_TRANSFER.md) justifies \(h<c_1\). The rooted finite sums are over occurrences, so repeated numerical values do not change the argument.

## 1. Use the actual first-child denominator

Convexity of \(L\) on \([h,c_i]\), the bound \(u_e\le c_i-g_e/p_{i-1}\), and the selected child being above \(h\) give
\[
 L(u_e)\ \le\ B_i-\sigma_i g_e,\qquad
 \sigma_i=\frac{B_i-d/K}{p_{i-1}(c_i-h)}
 \ \ge\ \frac{Q}{p_{i-1}}\ >0.
\]
Either the chord \(\sigma_i\) or the weaker \(Q/p_{i-1}\) may be used. Crucially
\(H_e\ge w_e g_e/L(u_e)\ge w_e g_e/(B_i-\sigma_i g_e)\) with positive denominator. The subtree's signed telescope is
\[
 J_e=\sum_{\text{nodes of }e} w_v(KL(v)-d).
\]
All its values \(v\) are at most \(u_e\). Hence
\[
 A H_p-J_0
 \ \ge\ K \sum_e\frac{w_e \sigma_i g_e^2}{B_i-\sigma_i g_e}
 \ =\ K \sum_e\frac{w_e g_e^2}{B_i/\sigma_i-g_e}.
\]
Apply Cauchy with the last positive denominator, using the at-most-one first edge of each rank per live parent. For \(\Gamma=\sum_{i=1}^{\ell}B_i/\sigma_i\),
\[
 \sum_e w_e(B_i/\sigma_i-g_e)\le W\Gamma-z_0,\qquad
 U+\frac{Kz^2}{W\Gamma-z}\ \le\ A(H-W),\qquad W\Gamma>z.
\]
The substitution \(z_0\mapsto z\) decreases \(x^2/(W\Gamma-x)\) on \(0<x<W\Gamma\). The original quadratic denominator was \(W S/Q\); the new one \(\,W\Gamma-z\le W S/Q-z\,\) is strictly smaller at \(z>0\).

With the coefficient parameters held fixed, optimizing over \(W\) gives the exact necessary discriminant conditions
\[
 AH-U-Az/\Gamma>0,\qquad
 (AH-U-Az/\Gamma)^2\ \ge\ 4AKz^2/\Gamma .
\]
Indeed the positive product \((W\Gamma-z)[A(H-W)-U]\) is a concave quadratic on the interval between its roots. With external lower/upper bounds for \(W\), take the maximum on that closed restricted interval instead of on all real \(W\). Rank-specific upper scores \(N_i\) may be used in the per-rank inequality with \(z_i=J_i/N_i\) and \(\Gamma_i=B_i/\sigma_i\) when \(J_i>0\); no division is needed for absent or zero-score ranks.

## 2. Optional complementary rank-price dispersion

The previous debit came only from \(B_i-L(v)\). The independent nonnegative part \(B-B_i\) is still available. In each subtree
\[
 (B-B_i)H_e \ \ge\ w_e g_e(b/c_i-1),
\]
using \(H_e\ge w_e g_e/B_i\) and convexity \(B_i\le Bc_i/b\), \(L(0)=0\). For \(M_1=\sum_e w_e g_e c_i\), Cauchy gives a total dispersion at least \([b z_0^2/M_1-z_0]_+\).

Take any valid bound \(b\le V_{\max}\le1\) for all live parent values; \(1\) always works. For \(v\le V_{\max}\) and \(c_i\le b\), the inequality \((v-c_i)_+\le v(1-c_i/V_{\max})\), the mass moment \(\sum_{i\le\ell}(f_i/F)c_i=\mu\), and Cauchy on the inactive masses give
\[
 M_1 \le M_1^+ =
 \min\!\bigl(WV_{\max},\,z_{\rm live}/Q-h(H-W)\bigr)
 \left[\mu-\frac{\mu^2}{(1-Q)V_{\max}}\right].
\]
The second branch of the minimum uses \(Q\sum_{\rm all}w_v v\le z_{\rm live}\) from LIVE_BLOCK (original total high live gain, not first-transition \(z_0\)), and \(v>h\) in every prefix subtree. It can be dropped if the live gain bound is unavailable. Actual \(M_1>0\) when \(U>0\), and thus any valid \(M_1^+>0\). Since the positive part \([b x^2/M_1^+-x]_+\) is nondecreasing for \(x\ge0\), add
\[
 K\,[b z^2/M_1^+-z]_+
\]
to the left of the denominator-corrected inequality in §1. This explicitly divides \(B-L(v)\) into two nonnegative summands before lower bounding each; neither is counted twice. If a fixed enclosing \(M_1^+\) is used, replace \(U\) by \(U+K[b z^2/M_1^+-z]_+\) in the displayed discriminant, while leaving \(z=U/N\) as before. Do not treat an unfrozen \(W,H\)-dependent dispersion cap as a quadratic coefficient.

## 3. Count-independent Jensen debit from the last inactive bid

This complementary alternative avoids \(\Gamma\)'s sum over inactive ranks. It uses the full \(B-L(v)\), so combine it with §§1–2 by taking the strongest lower debit, **not** by addition.

For a live parent at value \(v>b\), let \(g(v)=\sum_{i\text{ retained}} g_i(v)\), \(g_i(v)=(f_i/F)(v-c_i)\). At any admissible reserve that misses rank \(i\), the bid \(b=c_\ell\) is feasible and earns \(F(v-b)>0\); a lower bid below \(c_i\) earns at most \(F_{i-1}(v-R)\). Therefore its selected prefix child satisfies
\[
 u_e\le b-\frac{1-p_{i-1}}{p_{i-1}}(v-b).
\]
For \(v\le b\) use just \(L(u_e)\le B\). By the chord on \([h,b]\), with \(t=(B-d/K)/(b-h)>0\), this gives
\[
 \Delta_e:=B-L(u_e)\ \ge\ t(1-p_{i-1})(v-b)_+ .
\]
For \(v>b\), \(1-p_{i-1}=\sum_{j=i}^\ell f_j/F\). For each retained \(j\), \(f_j/F\ge g_j(v)/(v-c_1)\), so summing the upper triangular terms yields
\[
 \sum_{i\text{ retained}} g_i(v)(1-p_{i-1})
 \ge \frac{g(v)^2}{2(v-c_1)}
 \ge \frac{g(v)^2}{2(V_{\max}-c_1)} .
\]
Since \(g(v)\le L_0+(1-Q)(v-b)_+\) for \(L_0=(1-Q)b-\mu\ge0\), the last two inequalities imply
\[
 \sum_{i\text{ retained}} g_i(v)\Delta_e
 \ \ge\ \beta\,g(v)^2(g(v)-L_0)_+,\qquad
 \beta=\frac{t}{2(V_{\max}-c_1)(1-Q)}.
\]
For \(v\le b\), the same bound holds because all retained gains total at most \(L_0\). The nonnegative function \(y\mapsto y^2(y-L_0)_+\) is convex on \(y\ge0\): it vanishes below \(L_0\), its right derivative there is at least the left derivative, and its second derivative on the positive branch is \(6y-2L_0\ge0\). Include all live parents, even those with no retained prefix edge, in Jensen with total weight \(W\). The gain-weighted mean of \(\Delta_e\) is therefore at least
\[
 \delta(z_0)\ :=\ \beta(z_0/W)(z_0/W-L_0)_+ .
\]
Every retained child's \(L(u_e)>0\), so \(0\le\Delta_e<B\), and thus \(\delta(z_0)<B\). The entire signed subtree debit is at least
\(K\sum_e w_e g_e\,\Delta_e/(B-\Delta_e)\) by the exact first-child mass. The latter fraction is increasing and convex on \([0,B)\). Another Jensen step, this time using the gain masses \(w_e g_e\), and monotonicity in \(z_0\), give
\[
 \boxed{\quad \delta(z)<B,\qquad
 U+Kz\,\frac{\delta(z)}{B-\delta(z)}\ \le\ A(H-W).\quad}
\]
If \(\delta(z)\ge B\) the candidate is impossible; if \(z/W\le L_0\) the extra term vanishes. All coefficient definitions in this section are independent of the numbers of live or inactive ranks. For numerical use take a single enclosing \(V_{\max}\) (or \(1\)) and only divide after proving the positive denominator. This is a necessary gate, not an exclusion over all remaining scalar boxes.

## Reproduction

The exact Fraction regression in `verify_strengthened_leakage.py` creates synthetic descending transition trees (including shortened selected values) and exercises the rank-sensitive chord, rational mass debit, complementary rank-price dispersion and count-independent Jensen gate. It passed 518 retained transitions, 149 scalar gates and 66 positive count-independent debits. None of these counts is a proof of global coverage or a new finite-support theorem.
