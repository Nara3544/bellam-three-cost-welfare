# Positive joint Hessian for first insertion and fixed top-two survival split

This is an alternative two-axis convexity result for the true eight-cost equal-profit diagonal residual. Its proof yields uniqueness on each of finitely many convex superslices covering each activated ordered section (Section 5), not an unrestricted welfare lower bound. Unlike JOINT_FIRST_TOP, it keeps the *combined survival* of the top two hazards fixed rather than allowing the highest hazard to vary independently. Consequently neither result subsumes the other.

## 1. Coordinates and claim

Use hazards \((u,w_1,w_2,w_3,w_4,m,v)\), where \(u\) is first, \(m\) is penultimate, \(v\) is highest, all positive and ordered, and \(v\le3/10\). Set \(p=\sum_j w_j\), \(L=p+m+v\), \(A=L+u\), \(r=R-u\), and \(K=204903/45097\). Fix \(w,R\), and the top merged hazard \(B=m+(1-m)v\), and use \((u,m)\) as the only varying coordinates. Thus
\[
v=v(m)=(B-m)/(1-m),\quad v'=-(1-v)/(1-m),\quad
v''=-2(1-v)/(1-m)^2,\quad A_m=1+v'\ge0 .
\]
The complete hazard vector lies in the certified ordered first-face chamber
\[
177/512\le A\le403/512,\quad 19/1000\le r\le15/64,\quad
u\ge A/40,\quad d\le Kr .
\]
As before \(C=(1+r)/q\), \(d=C-1-r-A\), and \(F=C+dH-KG\). The claim is that the Hessian in these two fixed-parameter coordinates is positive definite at **every** point in this chamber; \(F\) itself need not be below zero. The directionwise derivatives are of the actual smooth residual, not the odds at variable \(K\).

## 2. Diagonal entries

Fix \(m\) first. Inserting the first hazard while keeping \(R\) fixed gives \(C_u=d_u=R Q/[(1-u)^2(1-m)(1-v)]>0\), where \(Q=\prod (1-w_j)^{-1}\), and \(C_{uu}=d_{uu}=2C_u/(1-u)\). As in JOINT_FIRST_TOP, \(H_u\ge R/r^2\) and \(H_{uu}\ge2R/r^3\), from the first-rank leaf alone; \(G_{uu}=0\). The signed tree quantities use the old suffix \((w,m,v)\) at \(R\), with old suffix weight \(H_s\) and child coefficient sum \(e=L-RH_s\ge0\). Every old nonroot insertion coordinate \(\ell_i\le L\), as in JOINT_FIRST_TOP. We therefore have
\[
F_{uu}\ge \frac{2C_u}{1-u}(1+H_{\rm lo})+2C_u R/r^2+2dR/r^3>0,\quad
R/r^2\le H_u\le R/r^2+ e_{\rm hi}R/(R-uL)^2 .
\]
Here \(H_{\rm lo}=h_s+u/r\) and \(e_{\rm hi}=(L-Rh_s)^+\). One may take \(h_s\) as the larger of the six-hazard root weight lower bound at \((L,R)\) from ORDERED_FACE_A40 and the four-hazard root weight lower bound at \((p,R)\) plus \(m/(R+p)+v/(R+p+m)\) for its two additional root children. All denominators are positive because \(L<1\).

Fix \(u\) next. Because the top survival is fixed, \(C_m=C_{um}=0\), \(d_m=-A_m\), and \(d_{mm}=-v''\). In the notation and under the already established frozen-coefficient monotonicity in TOP_MERGE_CURVATURE, with common five-hazard prefix \((u,w)\), the exact derivative is
\[
F_{mm}=-v''[H+K n(m)]-K[2v'n'(m)+v n''(m)]-2A_m H_m .
\]
The middle contribution is positive on the physical prefix step up to \(m\), by UNIFORM and ENDPOINT. Also \(n(m)\ge (p+u+m)/(R+p+m)\) by \(D=d/K\le r\). Thus the checker uses the lower bound
\[
F_{mm}\ge -v''\left[H_{\rm lo}+K\frac{p+u+m}{R+p+m}\right]-2A_m(H_m)^+ .
\]
The positive part is harmless weakening because \(A_m\ge0\).

## 3. Mixed entry and exact jets

Let \(h_0(t)\) be the H coefficient of a unit incoming numerator at \(t\) in prefix \((u,w)\) with scale \(r=R-u\), and let \(h_s(t)\) use prefix \(w\) and scale \(R\). The reuse of the symbol \(h_s\) from the preceding (scalar lower envelope) paragraph is avoided below by calling these functions \(h_{\rm all}\) and \(h_{\rm sub}\). Each has local rule
\[
(e+t)h(t)=1+\sum_j g_j(t)\,h_j(s_j(t))
\]
from TOP_MERGE_CURVATURE and LAST-SPLIT, with appropriate prefix scale and sum. The new highest child at the top split calls the prefix step at \(m\); the edge to the penultimate node at that cutoff itself has zero gain. Hence
\[
H_m=h_{\rm all}(0)+v'h_{\rm all}(m)+v h_{\rm all}'(m),\quad
(H_s)_m=h_{\rm sub}(0)+v'h_{\rm sub}(m)+v h_{\rm sub}'(m).
\]
The mixed derivative \(H_{um}\) is obtained by differentiating the first identity in \(u\) with slope \(r_u=-1\), including the \(u\) changes inside the prefix hazards. Both \(m\) and \(v(m)\) are independent of \(u\). An independent full-tree bivariate Exact Fraction check (`verify_joint_first_split_identities.py`) reproduced these mixed and diagonal formulas at 100 qualifying points; it is a regression, not the sign cover. The code calculates \(H_{um}=h_{{\rm all},u}(0)+v'h_{{\rm all},u}(m)+v h_{{\rm all},tu}(m)\) directly by bivariate outward interval Taylor arithmetic through the rational H rule. All factored gains \(g_j\ge0\) have their value intervals safely intersected with nonnegative values, leaving every derivative enclosure untouched.

Insertion gives \(G=G_s+u(1+e)\), \(e=L-RH_s\), so \(G_{um}=A_m-R(H_s)_m\). The mixed entry at fixed \(K\) is consequently exactly
\[
F_{um}=C_u H_m+dH_{um}-A_m H_u-K A_m+K R(H_s)_m .
\]
Use the displayed interval on \(H_u\) to enclose the only remaining univariate first-insertion derivative in this expression. The code groups its exact first-leaf term with \(-KA_m\), and encloses the rest by the interval between 0 and \(A_m e_{\rm hi}R/(R-uL)^2\) before subtraction. The wrapped activation upper bound \(d\le Kr\) reduces the \(d H_{um}\) dependency. The exact fixed-\(K\) Hessian is then positive definite if the two lower diagonal bounds are positive and their product exceeds the square of an upper bound on \(|F_{um}|\).

## 4. Proof cover and what convexity yields

The C++ cover starts with all ordered candidates in the stated closed boxes. All seven hazards start at least at \(177/20480\), which follows from the A/40 and \(A\ge177/512\) lower bounds. The highest hazard starts at \(177/3584\) by \(v\ge A/7\). A box can be excluded only if its hazard order, sum, A/40 floor or activation is impossible. The only interval tightening besides harmless nonnegative gains is sorted bounds propagated forward and backward. Every remaining box gets the Hessian sign test above or splits into two closed children. All decisions use outward dyadic integer intervals, with incomplete evaluation failing closed. Observed counts: 10,462 order/sum/floor exclusions, 28,567 activation exclusions, 319,153 accepted positive leaves, 358,181 splits, maximum depth 53. Run `g++ -std=c++17 -O3 verify_joint_first_split.cpp -o verify_joint_first_split && ./verify_joint_first_split`.

For fixed \(w,R,B\), every usual restriction on the first hazard and the radial coordinate is a linear bound in \(u\); ordering and the highest cap impose an interval in \(m\). At fixed \(u\), activation and the upper/lower bounds on \(A\) also give intervals in \(m\), since \(m+v(m)\) is increasing on \(m\le v\). The same is true of the A/40 floor, \(39u\ge p+m+v(m)\). At fixed \(m\), all constraints except activation are linear; activation requires a convex function of \(u\), \(C(u)-1-R-L-K(R-u)\), to be nonpositive. Thus the section is separately convex in each variable and the proved Hessian positivity supplies strictly positive curvature on every contained segment and uniqueness within every convex subregion of it. Joint convexity of the entire section is not inferred: in particular \(u+p+m+v(m)\le403/512\) is a *sublevel* of a concave function in these coordinates. A direct projection over this potentially nonconvex section is not justified by the smaller-domain Hessian alone. Section 5 gives the needed enlarged certificate and a concrete convex superslice; the separate JOINT_FIRST_TOP proof has an actually convex original section without such enlargement.


## 5. Convex hull enlargement and a second rigorous (finite-cover) six-coordinate projection

The same exact integer proof separately replays on the larger domain \(A\le4/5\), \(A\le42u\), keeping \(u\ge177/20480\), \(v\ge177/3584\), the original lower bound on \(A\), the original \(r\) bounds, ordering and activation. It passes with 10,497 linear/order exclusions, 28,888 activation exclusions, 319,715 certified positive leaves, 359,099 splits and maximum depth 53. This enlargement yields at most three convex superslices covering each original fixed-\((w,R,B)\) section, each with a unique minimizer. It does not imply that the whole original section is convex or that minimizing over their union gives a unique minimizer.

To see containment, for fixed \(B\) put \(f(m)=m+(B-m)/(1-m)\). Ordering and \(v\le3/10\) select an interval in \(m\) of width at most \(3/10\), on which \(0\le-f''(m)\le2/(7/10)^2=200/49\). Intersect this physical $m$-interval separately with the three closed intervals $[0,1/10]$, $[1/10,2/10]$, and $[2/10,3/10]$, dropping empty intersections. In each resulting piece the width is at most \(1/10\). For any finite convex combination of values in **one** of these pieces, Jensen's inequality gives \(f(\bar m)\ge\overline{f(m)}\). Conversely,
\[
f(\bar m)-\overline{f(m)}\le \tfrac12(200/49)\overline{(m-\bar m)^2}
    \le \frac{200}{49}\frac{(1/10)^2}{8}=\frac1{196}.
\]
The first inequality above follows from Jensen applied to the convex function \(f(m)+(100/49)m^2\); the second uses the variance bound of one quarter of the squared enclosing width. The residual chamber's scalar constraints therefore carry over as
\[
A(\bar u,\bar m)\ge\overline A\ge177/512,\quad
A(\bar u,\bar m)\le403/512+1/196<4/5,\quad
A(\bar u,\bar m)\le40\bar u+1/196\le42\bar u,
\]
where \(\bar u\ge177/20480\). The \(u,r\) constraints are linear, and the ordering constraints \(0<u\le w_1\) and \(w_4\le m\le v(m)\le3/10\) are products of intervals in \(u,m\). The bound \(v\ge177/3584\) is preserved because \(v(m)\) is monotone in the enclosed interval. Finally, activation \(d(u,m)-Kr(u)\le0\) defines a convex sublevel for fixed \(R,w,B\): it is the sum of the convex \(C(u)=(1+R-u)Q/[(1-u)(1-B)]\), the convex \(-f(m)\), and an affine function. Thus every convex combination of points in one fixed piece of the original section lies in the widened positive-Hessian domain. This addresses all segments within each piece; it says nothing about combinations spanning different pieces.

The compact convex hull of each closed piece has a unique minimizer of \(F\) whenever nonempty. Checking these (at most three) minima is sufficient for ruling out a violation in the original section. Equivalently one can minimize over an explicit convex superslice for each piece: take the box constraints on \(u,m\) intersected with that piece, the original lower-\(A\) constraint and activation, and the **chord lower envelope** \(f_{\rm chord}\) of \(f\) on the piece. Impose \(u+p+f_{\rm chord}(m)\le403/512\) and \(u+p+f_{\rm chord}(m)\le40u\). These last constraints are necessary for the original section within that piece, are affine, and imply the same \(1/196\) enlarged upper bounds above, so the superslice is convex and stays in the widened certified domain. The lower-\(A\) condition is convex as a superlevel of concave \(u+p+f(m)\). A singleton \(m\)-interval uses \(f_{\rm chord}=f\) at its single point. This explicit superslice avoids computing a general convex hull. The sufficient reduction now minimizes the first/penultimate hazards jointly in at most three convex superslices at each fixed four middle hazards, \(R\) and \(B\); there are still six outer coordinates, and no universal lower bound on their projected residual.

**Exact enlarged replay.** Run `python3 -B verify_joint_first_split_hull_scalars.py` for the exact bin and rational slack arithmetic. Then run `g++ -std=c++17 -O3 verify_joint_first_split_hull.cpp -o verify_joint_first_split_hull && ./verify_joint_first_split_hull`. It differs from the smaller-domain replay only by the relaxed A cap and ratio and required counts. It uses no residual-negative assumption and no numerical risk near a hull boundary.
