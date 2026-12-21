# Sharper chord envelope for a capped ordered top split

This is a mathematical sharpening of Section 5 of [JOINT_FIRST_SPLIT](JOINT_FIRST_SPLIT.md), with no changes to that published sign checker. The published at-most-three convex pieces remain valid. Here a sharper, explicit bound uses fixed top survival jointly with ordering and the top cap, avoiding a uniform second-derivative bound over the entire unphysical interval \([0,3/10]\).

## General lemma

Suppose the ordered pair \(m\le v\) obeys \(0\le m\le v\le c<1\), and fix \(B=m+(1-m)v\). Let \(f(m)=m+(B-m)/(1-m)\). The allowable interval for \(m\) is contained in
\[
\left[\max\{0,(B-c)/(1-c)\},\ h\right],\qquad h=1-\sqrt{1-B}\le c.
\]
The right bound follows from \(1-B=(1-m)(1-v)\le(1-m)^2\), the left bound from \(v=(B-m)/(1-m)\le c\), and \(h\le c\) follows because \(B\le 2c-c^2\). If \(B\le c\), the width is at most \(h\le 1-\sqrt{1-c}\). If \(B\ge c\), write \(B=2h-h^2\). The width \(h-(2h-h^2-c)/(1-c)\) is decreasing in \(h\in[1-\sqrt{1-c},c]\), since its derivative is \(1-2(1-h)/(1-c)\le-1\). Thus in all cases the width is at most \(1-\sqrt{1-c}\).

For any closed subinterval \([\alpha,\beta]\) of this physical interval, let \(\ell_f\) be the affine chord of \(f\), and \(Q=1-B\). The exact identity is
\[
f(m)-\ell_f(m)=
\frac{Q(m-\alpha)(\beta-m)}
 {(1-\alpha)(1-\beta)(1-m)}\quad(\alpha\le m\le\beta).
\]
Indeed \(f(m)=m+1-Q/(1-m)\); the affine terms cancel and subtracting the chord uses only the secant identity for \(1/(1-m)\). Since \(Q=(1-\beta)(1-v(\beta))\le(1-\beta)^2\) and \(m\le\beta\), the gap is at most
\[
\frac{(m-\alpha)(\beta-m)}{1-\alpha}
\le \frac{(\beta-\alpha)^2}{4(1-\alpha)}
\le\frac{(1-\sqrt{1-c})^2}{4(1-c)}.
\]
A singleton interval has gap zero. The same bound applies to Jensen gaps: \(f(\bar m)-\overline{f(m)}\le f(\bar m)-\ell_f(\bar m)\) by concavity and affinity of the chord.

## Eight-cost consequence

At \(c=3/10\), \(\sqrt{7/10}>5/6\), so the gap is strictly below \(5/504\). The standalone Fraction verifier checks \(403/512+5/504<4/5\) and \(5/504<2(177/20480)\). Thus the **single** chord of the whole allowable physical \(m\) interval in the Section 5 convex superslice gives \(A\le4/5\), \(A\le42u\) for every point. All other conditions in the explicit superslice are unchanged: fixed outer variables \(w,R,B\); order, top cap, and radial bounds; original lower A; and activation. Also include \(u\ge177/20480\) and \(v(m)\ge177/3584\) as explicit interval restrictions, which are necessary for original candidates. The original lower A is a convex superlevel of a concave function and the activation condition remains convex. The two old upper constraints are replaced by affine chord lower envelopes. Therefore this is a **single convex superslice containing the entire original fixed-\((w,R,B)\) candidate section**. On this superslice the unchanged certificate `verify_joint_first_split_hull.cpp` already proves a positive definite Hessian, so its unique minimizing pair suffices to screen every original candidate. This is not a claim that the original section is convex, nor uniqueness of a minimizer of a nonconvex original slice when the unique superslice minimizer lies outside it, and does not establish any of the six outer coordinates or the unrestricted welfare bound.
