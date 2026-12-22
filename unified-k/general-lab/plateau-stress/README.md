# Plateau stress: independent audit and an exact \(k=9,\ \ell=2\) witness

## Verdict

The piecewise-affine supersolution in [plateau-excess](../plateau-excess/README.md)
is sound under its stated low-two/high-contact and live-cutoff hypotheses. I
found no defect in the piece polynomial, the propagated monotonicity, the
running-max induction, or the root bound. Maximizer existence is not needed for
this supersolution.

The stress test found an **exact rational** nine-cost seller with two inactive
and six live positive root ranks. It satisfies high contact, \(h<c_1\), the
relaxed necessary-inequality system R1–R4 from
[prefix-cdf](../prefix-cdf/README.md), and the additional scalar screens listed
below. At the lower endpoint of the existing exact nine-cost witness bracket,
\[
K_{\rm lo}=\frac{44814591370690666}{10^{16}}
 =4.481459137069066\ldots,
\]
the new root upper bound and the exact canonical score are
\[
\boxed{U_{\rm pw}=1.138574868253937\ldots>1},\qquad
\boxed{S=0.913480149910193\ldots<1}.
\]
Thus the proposed exclusion \(U_{\rm pw}\le1\) fails, but the true inequality
\(S\le1\) still holds. **This is an upper-bound failure, not a true welfare
counterexample and not an attaining-seller witness.**

Decimals below are diagnostics only. Exact rational values, including full
numerators and denominators for the key slack quantities at \(K_{\rm lo}\), are
pinned in [results.txt](results.txt).

| \(K\) | \(U_{\rm pw}\) | exact \(S\) | \(U_{\rm pw}-1\) | \(1-S\) | \(U_{\rm pw}-S\) | R4 margin |
|---|---:|---:|---:|---:|---:|---:|
| \(K_{\rm lo}\) | 1.138574868253937 | 0.913480149910193 | 0.138574868253937 | 0.086519850089807 | 0.225094718343744 | 0.001775182729473 |
| \(K_{\rm hi}=44814591370690667/10^{16}\) | 1.138574868253937 | 0.913480149910194 | 0.138574868253937 | 0.086519850089806 | 0.225094718343744 | 0.001775182729473 |
| \(T_1=448146/100000\) | 1.138575143461068 | 0.913480391023868 | 0.138575143461068 | 0.086519608976132 | 0.225094752437199 | 0.001775405940035 |

Here \(K_{\rm lo}\) and \(K_{\rm hi}\) are the lower and upper endpoints of the
witness enclosure in `breaker/witnesses_k8_9_10.json`; they are not a claim that
the unknown true optimum equals either endpoint. The earlier cap is only
\(T_1-K_{\rm hi}=8629309333/10^{16}\) above that bracket.

## 1. Independent supersolution audit

### 1.1 Low charge and piece polynomial

Write \(x=v-b\), \(B(v)=A+Fx\), and let \(G(v)\) be the live gain. The regime
split gives
\[
L(v)\le L_{\max}+sNx.
\]
This is valid but deliberately conservative: a b-positive parent has the
sharper allowance \(L_{\max}\), and a b-zero parent has \(L=0\). The AM–GM
constant is applicable because the inherited hypotheses give \(A>qc>M/K\).

On each live-cost piece, exact affinity of \(G\) gives
\(R_{j0}+R_{j1}y\) as the local upper allowance. With the displayed \(u_j\) and
\(\lambda_j\), the certificate difference is
\[
(B_j+Fy)(u_j+\lambda_jy)-(R_{j0}+R_{j1}y)
 =C_0+C_1y+C_2y^2,
\]
where
\[
C_0=B_ju_j-R_{j0},\qquad
C_1=B_j\lambda_j+Fu_j-R_{j1},\qquad
C_2=F\lambda_j.
\]
The definitions imply \(C_0,C_1,C_2\ge0\). The verifier recomputes all three
coefficients exactly on every piece; it does not rely on sampled inequalities
as a substitute for this sign argument.

The propagation \(q_{j+1}=u_j+\lambda_j(x_{j+1}-x_j)\) and
\(u_{j+1}\ge q_{j+1}\) make the function nondecreasing. Evaluating the left
piece at an internal knot makes it left-continuous; an upward jump can occur
immediately to the right. This matches the original verifier's evaluation
convention and causes no induction problem.

### 1.2 Induction and running maximum

For an active child, the adverse-cutoff construction gives
\(\theta_i(v)<c_i<v\), so induction on the strictly lower cost prefix applies.
Since \(E=B+G\) and the certified function is nondecreasing, all live-child
terms absorb into \(G(v)\phi(v-b)\), leaving exactly the low-prefix denominator
\(B(v)\). The piece polynomial then bounds the raw source. Raw arguments at or
below \(b\) are bounded by \(N\le K+\phi(0)\). Taking the running maximum and
positive clip preserves the bound.

This proves the pointwise supersolution without selecting a maximizer and
without a sign case for \(K-N\). The external root bound additionally needs the
inherited placement \(t_i=\theta_i(1)\ge b\) for every positive live root edge
and the exact direct low term \(L(1)\). Those conditions are replayed exactly
for the displayed seller. Nonmaximizing cutoff placement and arbitrary root
placement remain outside the claim.

Directed rounding is also valid. Increasing \(N\) and \(L_{\max}\) to directed
upper enclosures increases the initial requirement and the local right-hand
allowance. The resulting fixed \(\phi\) therefore has more, not less, slack for
the true smaller constants; monotonicity of each individual \(\lambda_j\) in
the inputs is unnecessary.

## 2. Exact rational seller

Use six live ranks with a common aligned profit \(Y\). Put
\[
P_0=1,\qquad P_i=(1-a_i)P_{i-1}\quad(1\le i\le6),\qquad q=P_6.
\]
The low normalized masses are \(Q,u,v\) at costs \(0,c_1,c_2\), with
\(Q+u+v=1\). The full seller is
\[
c=(0,c_1,c_2,1-P_1Y,\ldots,1-P_6Y),
\]
\[
f=(Qq,uq,vq,qa_1/P_1,\ldots,qa_6/P_6).
\]
All entries are exact rationals. The stress witness uses denominator
\(D=10^6\) and
\[
\begin{aligned}
&(Q,u,v)=(828498,6415,165087)/D,\\
&(c_1,c_2)=(84476,89887)/D,\qquad Y=900691/D,\\
&(a_1,\ldots,a_6)=(51364,65364,76494,85070,91910,97607)/D.
\end{aligned}
\]
The verifier constructs the costs and masses from these formulas and asserts
strict cost ordering, unit total mass, and every subsequent identity.

The exact root cutoff vector is
\[
\theta(1)=(0,0,1-P_0Y,1-P_1Y,\ldots,1-P_5Y).
\]
At \(K_{\rm lo}\), the first two root terms have score zero and all six live
terms have positive score. The minimum high-contact gap is
\(0.005784121500581052\ldots>0\), and
\[
h=0.060053652564965\ldots<c_1=0.084476.
\]
Every positive root cutoff has zero running-max gap: the exact engine gives
\(n_K(t)=\psi(t)\) with zero-width intervals. The raw value at \(b\) also equals
\(N=n_K(b)\) exactly for this seller.

## 3. Necessary-constraint coverage

The verifier checks all of the following with exact arithmetic.

| Screen | Replayed condition |
|---|---|
| R1 physical aligned domain | \(D_i>0\), \(G_i\ge0\), \(U_i\ge s\), \(G_i=D_i-U_i+w\), \(0\le\rho_i\le1\), and \(E(U_i)=qD_i\) |
| R2 activation | \(AU_i/m'>1/T_1\) at every live rank |
| R3 scalar mass bounds | \(Q>57/100\), \(1-Q>1/24\) (stronger than the older \(1/26\)), and \(f_0>69/200\) |
| R4 high-equality necessary inequality | \(B(T_1,2)\ge1+(T_1-K)G_1\), where \(G_1=q\sum_i a_iY\) |
| High contact and activity | Every root high-contact gap is nonnegative; exact root cutoffs give two zero and six positive scores |
| LOW-TWO hypotheses | \(h<c_1\), \(A>qc>M/K\), both low-cutoff regimes and the affine allowance on an exact grid |
| LIVE_BLOCK scalar screens | \(C\ge1+\sum a_i\), \(C\ge\exp(\sum a_i)\), \(z\le(1-c_2)\sum a_i\), \(C\le(K+1)z\), \(C\ge(K+1)/K\), \(m'<KQc_1\), and \((1-Q)h\le w\le(1-Q)c_2\) |
| Local score ceiling | Every positive live root score is at most \(K+1\); the maximum is \(4.309908701403065\ldots\) at \(K_{\rm lo}\) |

The exponential screen is proved with a directed rational Taylor-remainder
upper bound, not a float approximation. For R4,
\[
B(T_1,2)=1.001775405940034\ldots,\qquad
G_1=0.258665616392324\ldots,
\]
so the debit-adjusted margin at \(K_{\rm lo}\) is exactly positive:
\[
B(T_1,2)-\bigl[1+(T_1-K_{\rm lo})G_1\bigr]
 =0.001775182729472777\ldots>0.
\]

**Scope of “satisfying necessary constraints.”** This is the relaxed
necessary-*inequality* filter, not the full attaining hypothesis set. High
equality \(S=1\) is not imposed and is in fact false at all three displayed
\(K\)'s. Wave3/R5 stationarity, the remaining \(H\)-dependent inequalities, and
global attainment or minimality are not proved. Consequently no attaining
seller or welfare counterexample is claimed.

## 4. Quantifying the lost inequality

At \(K_{\rm lo}\), the three different slacks are:

\[
\begin{aligned}
\text{failed certificate exclusion:}\quad
&U_{\rm pw}-1=0.138574868253937\ldots>0,\\
\text{true remaining inequality:}\quad
&1-S=0.086519850089807\ldots>0,\\
\text{certificate slack over the true score:}\quad
&U_{\rm pw}-S=0.225094718343744\ldots>0.
\end{aligned}
\]

The single global affine certificate is weaker still:
\(U_{\rm glob}=3.412733325067022\ldots\). The conditional \(K+1\) ceiling does
not rescue the exclusion here: \(U_{\rm ceil}=1.417865006419308\ldots>1\), and
the minimum arithmetic leaves \(U_{\min}=U_{\rm pw}\) at the root cutoffs.

A true counterexample would require evidence about the actual score or an
attaining profile, not merely a loose upper bound. Here the exact score is
strictly below one, so the example specifically measures how much exclusion
power the new certificate loses.

## 5. Reproduction

From the repository root:

```sh
python3 -B unified-k/general-lab/plateau-stress/verify_plateau_stress.py \
  > unified-k/general-lab/plateau-stress/results.txt
```

The verifier uses only the Python standard library and a read-only import of
`unified-k/breaker/canonical_k.py`. It independently rebuilds the aligned
majorant and piecewise certificate, replays both low-charge regimes, checks all
piece coefficients, and compares zero-width exact engine scores with a separate
raw recursive computation. Float values are printed only as diagnostics. No git
operations or delegated workers were used; only this directory was written.
