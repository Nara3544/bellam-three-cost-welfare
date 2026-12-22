# A1 audit: right-limit Motion 3 ratio at \(j=2\)

**Scope.** This note audits only the right-side ratio
\[
\mathcal R_r:=\frac{|\mathrm{RHS}_r|}{|K_P(c_2)|}
\]
from Motion 3, equation (15) of [`../../prover/PROJECTION_AND_VARIATION.md`](../../prover/PROJECTION_AND_VARIATION.md). The numerator is the strict-drop/right-derivative convention at the staircase kink. It does not analyze \(\mathrm{RHS}_l\).

## Conditional asymptotic derivation

Assume a sequence of strict-drop competitors with \(j=2\), \(a_k<c_1<c_2\),
\[
\Delta_1:=c_1-a_k>0,\qquad \Delta_2:=c_2-c_1>0,
\qquad \Delta_1,\Delta_2\to0,\quad \Delta_1/\Delta_2\to\lambda\in(0,\infty).
\]
Assume additionally that (i) the continuous Bellam limit and its right derivatives at \(a\) govern the discrete quantities uniformly along the sequence, (ii) the first term of (15) is \(o(\Delta_1+\Delta_2)\), (iii) Terms 2 and 3 of (15), with the right-hand derivative convention at the kink, each equal \(-f(a)Z_2(a)N'(a+)\Delta_2+o(\Delta_2)\), and (iv) the prefix displacement obeys
\[
K_{P_k}(a_k)=o(\Delta_1+\Delta_2).
\]
Then using \(K(a)=0\), \(K'(a+)=F(a)J(a)\), and the right-side expansion,
\[
K_{P_k}(c_2)=F(a)J(a)(\Delta_1+\Delta_2)+o(\Delta_1+\Delta_2),
\]
\[
\mathrm{RHS}_r=-2f(a)Z_2(a)N'(a+)\Delta_2+o(\Delta_2).
\]
Since \(\lambda\) is positive and finite, division is valid asymptotically and gives
\[
\boxed{\lim\mathcal R_r=C\,\frac{1}{1+\lambda}},\qquad
C:=\frac{2f(a)Z_2(a)N'(a+)}{|F(a)J(a)|}.
\]
The cited Team D evaluation gives \(C\approx1.75228\). Thus at \(\lambda=1\),
\[
\lim\mathcal R_r\approx 1.75228/2=0.87614=87.614\%,
\]
which agrees with Team D's reported 87.61% equal-load value. At general positive \(\lambda\), this conditional expression exceeds one precisely when \(0<\lambda<C-1\), i.e. approximately \(0<\lambda<0.75228\).

## What is and is not established

Equation (15) itself is an exact finite-\(k\) inequality, but the asymptotic expansions above are conditional. In particular, \(K_{P_k}(a_k)\) can be order \(1/k\), the same scale as the gaps when they are order \(1/k\). Team D explicitly flags this shift as uncomputed. Therefore the formula with only \(\lambda\) is justified if the prefix shift is negligible relative to the gaps (or is otherwise separately shown to cancel/be controlled); it does **not** follow from \(\Delta_1/\Delta_2\to\lambda\) alone. If instead
\[
K_{P_k}(a_k)/(\Delta_1+\Delta_2)\to\eta,
\]
and the denominator limit is nonzero, the corresponding conditional ratio is
\[
\frac{2f(a)Z_2(a)N'(a+)}{|F(a)J(a)(1+\lambda)+\eta|}.
\]
The stated data do not determine \(\eta\), nor prove the uniform discrete-to-continuous expansions or the negligible first-term estimate for every such sequence. Those remain hypotheses/open verification obligations. This is a right-side partial result, not a proof that Motion 3 rules out a strict drop.

**Sources:** Team D's asymptotic analysis in [`../teamD_effective_and_audit/EFFECTIVE_K1_ANALYSIS.md`](../teamD_effective_and_audit/EFFECTIVE_K1_ANALYSIS.md), §1.4; exact finite-\(k\) equation (15) and its right/left kink convention in [`../../prover/PROJECTION_AND_VARIATION.md`](../../prover/PROJECTION_AND_VARIATION.md), Motion 3.
