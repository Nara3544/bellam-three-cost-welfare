# A rigorous candidate chamber for the nine-cost diagonal

This is an exact necessary-domain check for a global minimum of the equal-profit threshold-tree family with nine seller costs (eight positive hazards and zero). It does **not** prove a guarantee at this support, nor a diagonal reduction for unrestricted sellers.

Use \(a_1,\ldots,a_8\in(0,1)\), \(A=\sum_i a_i\), \(Q=\prod_i(1-a_i)^{-1}\), \(r=(1-x)/x\), and \(V=\sum_i(a_i-A/8)^2\). The strict rational nine-cost witness from [the exact witness verification](https://github.com/Nara3544/bellam-three-cost-welfare/blob/2eb60a66b872752597c88eed0e6121cc153bbf7a/unified-k/breaker/verify_witnesses_k8_9_10.py) has odds strictly below
\[
 K_{\rm w,9}=44814591370690667/10^{16}.
\]
This cap is greater than the local nine-cost value only through the witness upper check, not (for these purposes) an assertion about global equality. [FAMILY-INTERIOR](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/continuous/rate/FAMILY-INTERIOR.md) gives open-cube attainment and strict activation at an interior minimizing diagonal. At every such minimizer,
\[
\boxed{\quad 9/25\le A\le79/100,\quad1/50\le r\le113/500,\quad
 0<a_i<3/10,\quad V\le\min(13/200,A^2/4),\quad a_1>A/50 .\quad}
\]
The last conclusion concerns rank one **only**. Without a strict all-rank ordering proof at nine costs, do not convert it to eight per-rank floors.

## Flow and moment proof at a general hazard count

For \(m\) positive hazards, \(G\le A+(A^2-S_2)/4\), \(S_2=\sum a_i^2\), by the analytic prefix gain bound in FAMILY-INTERIOR §1. Also
\[
 G\le A+\frac{m-2}{2(m-1)}\int_0^A\frac{p^2}{r+p}\,dp
\]
because a root-child prefix has at most \(m-1\) hazards, so its sum of pair products is at most \((m-2)p^2/[2(m-1)]\) by Cauchy, and the left rectangles for the increasing integrand underestimate the integral. Use the four-panel directed trapezoid upper sum. The root weight lower estimate uses the midpoint sum for the convex \(1/(r+p)\) and the extra left-gap term \(S_2/[2(r+A)^2]\). The full weight satisfies \(H\ge H_{\rm root}+(G-A)/(r+A)\), since the normalized denominator of each non-root-edge contribution is at most \(r+A\).

For a single hazard at least \(b\ge A/m\), use
\[
 Q\ge[(1-b)(1-(A-b)/(m-1))^{m-1}]^{-1},\qquad
 S_2\ge b^2+(A-b)^2/(m-1).
\]
For any closed sum slab with \(A\ge b\), these bounds use the same monotone AM–GM and Cauchy endpoint choices as the pinned [stationarity proof §§9–10](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/eight-lab/DIAG_STATIONARY.md). The mean and variance refinement is
\[
 Q\ge (1-A/m)^{-m}(1+V/2+V^2/8),\qquad S_2=A^2/m+V,
\]
by the strong lower support of \(-\log(1-t)\) and the nonnegative exponential truncation. This argument is exactly the same at \(m=8\) as the [seven-hazard gate](https://github.com/Nara3544/bellam-three-cost-welfare/blob/48b802b8e8bb8541719f46c505505f022da672fd/unified-k/eight-lab/shape-moment/SHAPE_MOMENT_GATE.md); the positions of minima are not sampled.

With \(d=(1+r)(Q-1)-A\), strict activation and the witness comparison imply \(d<K_{\rm w,9}r\) and \(C+dH<K_{\rm w,9}G\). Because \(K_{\rm w,9}-d/(r+A)>0\), substituting an upper bound on \(G\) in the rearranged residual inequality preserves its direction. Initial coarse scalar restrictions and the finite-hazard scan give \(A\in[659/2048,1933/2048]\), \(31/2000<r<2/5\), and \(a_i<37/100\). The flow scan with \(m=8\) gives \(A\in[181/512,203/256]\), \(19/1000<r\le117/512\), and \(a_i<3/10\). Four compact exact moment tests from that box give the tighter \(A,r,V\) outputs above.

## First rank: one lower support deletion, valid without order

Use the same tilted first-hazard insertion proof as [ordered-face-a40 §§1–3](https://github.com/Nara3544/bellam-three-cost-welfare/blob/c7a5292a703db3f4d843e816961a1ff96c8fe70a/unified-k/eight-lab/ordered-face-a40/README.md), here with seven remaining rather than six hazards, \(K_{\rm w,9}\) as fixed comparison, and the proven shorter-diagonal odds floor \(K_8=204903/45097>K_{\rm w,9}\) from the [eight-cost diagonal milestone](https://github.com/Nara3544/bellam-three-cost-welfare/blob/8ce0846331838da57aed263acbef9d1b96896f18/unified-k/eight-lab/diagonal-milestone/DIAGONAL_MILESTONE.md). No sharp unrestricted eight-cost claim is needed. Precisely, let \(u=a_1\), \(R=r+u\), \(p=A-u\). For \(t\in[0,u]\) insert first hazard \(t\) and let physical radial \(R-t\); the suffix's old tree weights are unchanged. If \(P\) is its inverse survival, \(C(t)=(1+R-t)P/(1-t)\), \(d(t)=C(t)-1-R-p\), \(G(t)=G_0+t(1+e)\), \(e=p-RH_0\), and \(H(t)=H_0+\sum c_i t/(R-t\ell_i)\) where the root terms satisfy \(c_{\rm root}=\ell_{\rm root}=1\). The fixed comparison residual has
\[
\begin{aligned}
 T(0)&\ge(K_8-K_{\rm w,9})G_0,\\
 T'(0)&=RP(1+H_0)+(d_0/R-K_{\rm w,9})(1+e),\\
 \tfrac12T''(t)&\ge RP(1+H_0)+P+d_0/R^2 .
\end{aligned}
\]
The same exact scalar interval transport and optional 16 closed gain slabs implement this inequality at \(w=u/A\le1/50\), using \(m=8\) original and \(m=7\) suffix gain, weight and inverse-survival envelope constants. At fixed \(A\), the AM–GM upper survival conditional on first fraction \(w\) increases in \(w\le1/50<1/8\), so the previous choice of the upper \(w\) endpoint remains valid. On every validated closed cell \(T(u)>0\) or the original candidate fails activation or the scalar comparison, a contradiction. This proves \(a_1>A/50\), and none of the other unknown hazard inequalities are asked for by this floor.

## Replay and next scope

    python3 -B verify_k9_diagonal_scalar.py
    g++ -std=c++17 -O3 verify_k9_shape.cpp -o verify_k9_shape
    ./verify_k9_shape
    g++ -std=c++17 -O3 verify_k9_first_floor.cpp -o verify_k9_first_floor
    ./verify_k9_first_floor

Expected 973 initial scalar nodes, 2,548 finite slabs, 12,577 flow leaves; shape splits \(5015,1025,2768,2721\). The first-rank proof has 2 activation, 363 scalar, 1,081 face exclusions on 1,445 splits, depth 19. The two tentative stronger floors \(A/40,A/45\) were not certified by this scalar check and are not claimed false. Useful next work is extending the range of valid exchange inequalities. The first two existing adjacent-pair proofs and the final two analytic pair proofs already match the unchanged \(A<1,\ a_i<.3,\ r>0,\ \kappa<91/20\) constraints; a general ordering theorem for nine-cost minimizers is separate.
