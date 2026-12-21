# Strict convexity along a split of fixed highest-two survival

Status: exact eight-cost diagonal shape restriction. This is a different projection from the single highest-hazard elimination of LAST_HAZARD_ELIMINATION and the joint first/highest-hazard projection; it preserves the survival product of the top two hazards, not either hazard alone. It is not a new whole-domain welfare lower bound.

## 1. Fixed parameters and candidate section

Fix the five lower hazards \(a_1\le\cdots\le a_5\), radial parameter \(r>0\), and merged highest-two hazard \(b\in(0,1)\). The split is \((u,v(u))\) with \(u=a_6\), \(v=a_7\), and
\[
 v=\frac{b-u}{1-u},\qquad (1-u)(1-v)=1-b,\qquad
 v'=-\frac{1-v}{1-u},\quad v''=-\frac{2(1-v)}{(1-u)^2}.
\]
For the complete ordered seven-hazard vector assume
\[
\begin{gathered}
0<a_1\le\cdots\le a_5\le u\le v\le3/10,\quad
177/512\le A=\sum_{j=1}^5 a_j+u+v\le403/512,\\
19/1000\le r\le15/64,\quad
d=(1+r)(1/q-1)-A\le K r,\qquad K=204903/45097,
\end{gathered}
\]
where \(q=(1-b)\prod_{j\le5}(1-a_j)\) is constant. All these inequalities are necessary for a hypothetical global minimizing equal-profit diagonal below the milestone, after [prior diagonal localization](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/eight-lab/DIAG_STATIONARY.md#10-scalar-restrictions-using-the-tree-flow) and strict sorting. No near-face floor is needed. At this fixed comparison \(K\), put \(C=(1+r)/q\), \(D=d/K\), and \(F=C+dH-KG\). By [TRUE-RADIAL](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/continuous/rate/TRUE-RADIAL.md) §2, \(F=G(B/L-K)\) with \(G>0\), so its sign detects violations of the fixed odds level inside the family.

**Result.** At every point of this section \(F''(u)>0\) along the fixed-\(b\), fixed-\(r\) direction. Thus its restriction is strictly convex on the (possibly empty or singleton) section and has exactly one minimizer if the section is nonempty. It suffices to test that minimizer for a violation in the section. This gives a one-coordinate projection with an exact monotone derivative characterization, but does not remove the need to cover the remaining seven coordinates. In particular it does not prove joint convexity with \(r\) or with a separate first-hazard direction.

Indeed \(A'=1+v'=(v-u)/(1-u)\ge0\) on \(u\le v\), so \(A\) is increasing until equality, strictly so in the interior. The ordering inequalities \(a_5\le u\le v\le3/10\) already cut out a single interval in \(u\), and every lower or upper condition on \(A\) further intersects by an interval. Activation is just \(A\ge C-1-r-Kr\). The resulting set is compact since \(u,v\) are bounded away from 0 by the fixed \(a_5\ge a_1>0\) and below 1. Monotonicity of \(F'\) implies the minimum is at the left boundary, the right boundary, or the unique root of \(F'\) in between, according to the derivative signs. For rational fixed parameters the section endpoints are specified by linear or quadratic conditions on \(u\), and the equation for an interior minimizer is polynomial after clearing the positive denominators.

## 2. Exact split curvature

Use the raw coefficient \(n(t)\) of the common five-hazard prefix in [LAST-SPLIT](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/continuous/rate/LAST-SPLIT.md) (2), with **\(D\) frozen at its value at the point** whenever a derivative of \(n\) is taken. For the same prefix let \(h(t)\) be the H coefficient of a unit incoming-gain branch at coordinate \(p+t\), \(p=\sum_{j\le5}a_j\), \(e=r+p\). It has the positive recursion
\[
(e+t)h(t)=1+\sum_{j=0}^4 g_j(t)h_j(s_j(t)),
\quad h_j(s_j)\text{ the corresponding coefficient of prefix length }j,
\]
with \(s_j(t)=a_{j+1}\prod_{m=j+2}^{5}(1-a_m)(1-t)\) and \(g_j(t)=a_{j+1}-s_j(t)\), and analogous formulas at each shorter prefix. Thus for the full vector,
\[
\begin{aligned}
H&=H_{\rm pre}+u h(0)+v h(u),\\
G-DH&=(G-DH)_{\rm pre}+u n(0)+v n(u).
\end{aligned}
\]
The full \(H\) formula and the first-principles branching proof are independent of the chosen \(D\). For the second identity, it is enough to apply LAST-SPLIT (5) and note that the endpoint coefficient of the prefix with \(u\) inserted equals the five-prefix's \(n(u)\), since the connecting \(u\) edge has zero gain at that endpoint. In the same way \(H\)'s highest contribution invokes \(h(u)\). These representations eliminate all appearances of \(v\) inside the branch recursion.

Differentiating along fixed \(b\) but now letting \(D(u)=(C-1-r-A(u))/K\) in the full residual gives
\[
F''=-v''\bigl[H+K n(u)\bigr]-K\bigl[2v'n'(u)+v n''(u)\bigr]-2(1+v')H',
\qquad H'=h(0)+v'h(u)+v h'(u).                                  \tag{1}
\]
Here only the frozen \(n\) and the actual \(H\) derivatives appear; \(d'=-1-v'\), \(d''=-v''\). Formula (1) follows also by applying the product rule directly to \(dH-KG\). On the physical step \(0\le t\le u\), \(n'(u)>0,n''(u)<0\) follow from [UNIFORM](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/wave3/teamB_localization/UNIFORM.md) and [ENDPOINT](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/wave3/teamB_localization/ENDPOINT.md): \(K<91/20\), the physical buyer value is \(1-P_5(1-t)/(1+r)\), and \(n(t)\) is the raw function divided by \(K\). At the right endpoint use the left rational branch only. Strict negativity of its second derivative persists there from the induction identity \(E n_{\rm raw}''=(E n_{\rm raw})''-2E'n_{\rm raw}'\), since the first term on the right tends to a nonpositive limit, \(E'>0\), and UNIFORM gives a strictly positive endpoint slope. Since \(v'<0\), the middle term in (1) is positive; it can be dropped for a lower bound. Also \(1+v'\ge0\), and
\[
 n(u)\ge\frac{p+u}{e+u},\qquad H\ge\frac{p+u}{e}+\frac{v}{e+u}.
\]
The first is LAST-SPLIT (2)–(3) by \(D\le r\). For the second, \(H_{\rm pre}\) contains root children of total normalized incoming gain \(p\) and denominators at most \(e\), and \(h(0)\ge1/e\), \(h(u)\ge1/(e+u)\) from their own root weights. It remains to check the strict positive margin
\[
\frac{p+u}{e}+\frac{v}{e+u}+K\frac{p+u}{e+u}
 -\frac{(v-u)(1-u)}{1-v}\,[h(0)+v'h(u)+v h'(u)] > 0.                \tag{2}
\]
Indeed multiply (2) by \(-v''>0\) and use \(2(1+v')/(-v'')=(v-u)(1-u)/(1-v)\).

## 3. Exact certificate of (2)

`verify_top_merge_curvature.py` covers the closed candidate ranges in \((a_1,\ldots,a_5,u,v,r)\). The proof cover allows all earlier hazards, including \(u\), to start at zero. Only \(v\) can start at \(177/3584\) by \(v\ge A/7\); no such floor on \(u\) is used. Allowing zero in the cover only enlarges the checked range; the claim concerns genuine positive ordered diagonal profiles. Sorted propagation tightens each enclosing box by prefix maxima of lower endpoints and suffix minima of upper endpoints; it never removes a sorted point. Discard only empty boxes, impossible sums, or demonstrably failed activation. Bounds are outward integer intervals on a \(2^{-48}\) grid. Verify the strict lower endpoint of (2) after differentiating the positive \(h\) recursion one coordinate at a time by the exact quotient rule. No sign of \(h'(u)\) alone is required.

An interval whose denominator might vanish is subdivided. An unresolved mesh or >1,000,000 splits fails closed. Two children are closed and cover their contracted parent. The run returns (outside, positive, splits) = \((1291,9221,10511)\), with no unclassified leaves. Separately 80 exact rational tests compare (1) against independent full-path second directional AD under fixed survival \(b\), including variation of \(D\) through \(d(u)\); they are regression tests, not the cover proof.

Run with assertions: `python3 -B verify_top_merge_curvature.py`. This uses only standard Python.