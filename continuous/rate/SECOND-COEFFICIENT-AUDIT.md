# Independent audit: exact second-order coefficient enclosure

Reviewed verify_second_coefficient.py at source SHA256 with terminal LF `31a82ccd91dbbb05822446545e0c9b6f324773a5e857011cede9b4c9a515776a`, plus the independently reviewed analytic formula in SECOND-ORDER.md, p=F(a) from live FAMILY, and the already independently replayed displacement gain. Scope is the unrestricted asymptotic coefficient supplied by the eventual staircase theorem, not the finite seven-cost exterior.

## Physical ODEs

The first backward pass determines \(T(a)\) from the correct top values \(E_1,L,1\), where \(L=H-1\). The second uses top values \(Z_2=L^2,\ Z_3=L^3,\ R=R_1,\ N=N_1,\ d_0=(1-g)(T(a)-1),\ B=H\) and starts the two integrals at zero. With physical gap \(u=H-r>0\), \(F=L/u\), \(f=L/u^2\), \(Q'=wf/E\), all recursions are signed for the direction as appropriate. In particular \(Z_2'=-2w,\ Z_3'=-3Z_2,\ R'=gEf,\ N'=R/E^2\). The backward integrals give \(I=\int\sqrt A\), \(V_{\rm inv}=\int f/\sqrt A\), hence the source's \(\mu=IV_{\rm inv}/2\) is exactly \(\frac12\int P\). The directional Taylor reciprocal of \(H-r\) has coefficient recurrence \(v_j=\mathrm{sgn}\, v_{j-1}/(H-r_0)\), because every sweep is in a positive step coordinate with \(r=r_0+\mathrm{sgn}\,t\).

For the forward pass define \(A_1=\int_a^r PN'\), \(A_2=\int_a^r PN'/(H-s)\), \(A_3=\int_a^r(r-s)PN'/(H-s)\), \(S=\int_a^r Y f\), and \(\xi'=-P/2\). Then \(A_3'=A_2\), and the physical derivative
\[
 Y'=\frac{-N'\xi-gP/2+A_1/2-2A_3+C F+S-FY}{E}
\]
follows by differentiating the continuous equation \(LY=U_1+C(E+m)\) once. Initial value \(Y(a)=[C(E(a)+m)-(1-g)\mu]/E(a)\) follows directly at the switch where the kernel is zero. Thus the forward system is the same \(Y\) as the theorem, not a slope-only alternative. At \(H\), the two constant loss terms cancel since \(\xi(H)=-\mu\) and \(N(H)=1\), leaving the integral of \((H-r)Yf-P[(H-r)N'+N]/2\) plus \(CH\) for \(E(H)Y(H)\). This vanishes by the analytic adjoint identity; the source encloses zero rather than presuming exact arithmetic cancellation. Consequently the high contributes zero in both \(\mathcal B_1\) and \(\int\xi Y\,dM\), so those ODEs correctly integrate only the low density.

## Cubic residual and final combination

Again with gap \(u=H-r\), \(f'=2f/u,\ Z_2'=-2w,\ J'=2TN'-gQ'-wN''\), \(N''=(gf-2FN')/E\). Expand \(A'=f'(J+2N'Z_2/u)+f(J'+2N''Z_2/u-4N'w/u+2N'Z_2/u^2)\) in SECOND-ORDER (5). After factoring \(d^2 f=P d\), the simplified source result is exactly
\[
 J/(6u)-J'/12-N'Z_2/(2u^2)+N'w/u+
 N''(Z_3/u^2-Z_2/u)/2 .
\]
The cancellation of the two \(f'N'Z_2\) terms occurs before interval evaluation. In the code, series product of gap \(H-r_0-t\) with \(Yf\) or \(PN'\) introduces a previous-order subtraction, as required by the high-check integrand. The oscillation term uses the correct \(+\omega[Z_2/u-Z_3/u^2-w/6]/2\). Combining \(L_2=K_\xi-K_2\) and \(-U_2+L_2-C B_1\) over positive \(B\) matches the theorem. Subtracting the independently verified displacement gain yields the \(n=k-1\) coefficient; adding \(C\) yields the \(k\) coefficient.

## Directed arithmetic

Uses the same audited signed dyadic arithmetic/logarithm and strict first-exit tube as DISPLACEMENT, now with unaugmented physical-price value states, 320 steps and derivative arrays of orders 0–16, plus order-17 tube remainder. Step is \((1-a)/320\) rather than a fixed constant; applying the same enclosure in both step and repeated origin safely encloses all intended parameters. Checking all degrees by coefficient matching means the term at order 17 is the scaled derivative for Taylor's theorem. The chosen reference start or finish may have a small interval despite a single actual parameter pair, which is outward. Any denominator with nonpositive range or rejected tube fails the run and cannot certify a sign. The absolute moments checked at the adjoint endpoint and the repeated backward/forward recurrences are useful consistency checks, not prerequisites replacing the analytic definitions.

An independent floating backward/forward ODE diagnostic uses a different integration path from the parent's quadratures and gives \(D\approx -0.0067968202568850\), with top identity residual \(8.4\cdot10^{-14}\). This is not evidence of rigorous enclosure and is kept separately from the exact standard-library replay. Exact replay documentary output will be appended upon exit.
