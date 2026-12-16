# Independent audit and exact replay: parameter displacement

Reviewed DISPLACEMENT.md and verify_displacement.py without modifying the producer. Its rational physical parameters and continuous optimum ratio match the strict endpoints in live continuous/global/FAMILY.md. The option to set both first derivatives of the ratio's jet to zero is used only at the exact optimum guaranteed interior by FAMILY; it does not claim vanishing throughout the input interval. All sensitivity states consequently enclose that physically correct pair of derivatives, irrespective of wrapping over extraneous points in the value box.

## Coefficients and initial data

The change from \(r\) to \(y=(1-r)/(1-a)\) fixes the integration interval. Inverse \(H-r=L+(1-a)y\) coefficients match the geometric recurrence; the \((1-a)/(j+1)\) factor in every step is the backwards physical derivative followed by series coefficient integration. The active-prefix equation yields \(R'=gEf\) and \(R(a)=(1-g)mp\) as stated: \(E(a)=ap\), canonical derivative is \((1-g)m/(pa^2)\), and hence \(E(a)^2 N'(a)=(1-g)mp\). Integration by parts gives
\[
 \int_a^1 E f = E_1-E_a p-\int_a^1 F^2
 = E_1-E_a p-L(1-p)
\]
because \(F'=F^2/L\). Above the top cost \(N(H)-N(1)=R_1(1/E_1-1/(E_1+L))\), fixing the sign of \(N_1\). The high contributes \(1,L,L^2\) to \(T,w,Z_2\) at the top and \(H\) to \(B\); the backward low-target term begins at \((1-g)(T(a)-1)\). The calculator integrates this twice so this endpoint input is itself directed.

## Interval and Taylor arithmetic

All stored endpoints are integer multiples of \(2^{-192}\). The signed interval product and positive-denominator division use all four endpoints and directed floors/ceilings; square roots use integer isqrt. For the positive logarithm let \(u=(x-1)/x\in(0,1/2)\). Beyond order 210 the tail is at most \(\frac{2^{-211}}{211(1-1/2)}<2^{-210}\), smaller than a working-grid unit. The reverse Horner loop includes every coefficient and the extra upper unit certainly bounds the tail. For the larger log, \(8=(3/2)^3(4/3)^3\) exactly.

The strictly enclosing tube checks every value and both sensitivity states, requiring \(X_{\rm initial}+[0,h]F({\rm tube})\) in its interior. This is the first-exit test for the smooth actual augmented system, not a numerical convergence assumption. Every inverse or square-root argument used at degree zero must have positive interval lower endpoint. The first Taylor arrays contain orders \(0,\ldots,15\) (ORDER−1 iterations append a term after each iteration), and the residual tube arrays contain orders \(0,\ldots,16\). The coefficient by matching is \(Y^{(16)}/16!\), so the exact pointwise Taylor theorem employs the interval at an intermediate point in the tested tube; Horner evaluation then encloses the true step. Using a dyadic interval enclosing the exact rational \(1/160\), and its correct multiple for each starting time, is outward. Empty or nonresponsive tubes cannot pass. The direct interval \(C\) result and all dynamic checks exit cleanly.

## Hessian and replay

At the exact optimum \(\Phi=0\), its normalized-coordinate gradient vanishes, and the denominator is positive, so all product-rule terms except the congruence survive only as zero. Holding \(A=g_*/(1-g_*)\) fixed, one first derivative of \((\Phi_b,\Phi_h)\) in physical coordinates suffices. Taking the overlap of two true enclosures of the same cross entry is valid; the checker also proves the positive determinant before inversion. An independent replay separately formed all three closed second-derivative formulas for \(\Phi\) printed in live FAMILY §4 and multiplied the full \(J^\top \nabla^2\Phi J\). All three intervals overlapped the producer's differentiated-gradient enclosures, with no change to its code. Therefore the two ways of forming the Hessian agree on rigorous enclosures.

The unmodified standard-library producer exited 0 and yielded:
```text
C, C_H, C_a: [14064679549108666844595926,14064679549108666880243476]/10^26 [-8690175753391816454750265,-8690175753391815666531426]/10^26 [-46046109486655750677260988,-46046109486655737724670057]/10^26
M_HH, M_Ha, M_aa: [8140373318328527036913176,8140373318328527042417624]/10^26 [17365933759247254553915722,17365933759247254558343925]/10^26 [129635657407484743217282886,129635657407484743245283291]/10^26
Displacement H,a: [43375338602458349439642337,43375338602458392962845603]/10^26 [29709092148962990525255314,29709092148963006412653040]/10^26
Half b^T M^-1 b: [8724637128292689236369952,8724637128292696880250539]/10^26
```
All claimed decimal endpoints are wider than the actual directed enclosures. The independently checked result concerns the displacement and its gain, not the total second-order coefficient until the separate \(D_{\theta_*}\) computation is rigorously enclosed.

Replay source SHA256 with terminal LF: `8b7770b5ad67b3f4091b55950ef225e3af54307cbc44043123370c793f0e0a5a`. The independent closed-form Hessian overlap test can be appended after the original standard-library source; it prints `PASS independent direct Hessian overlap` and does not weaken any original assertion.
