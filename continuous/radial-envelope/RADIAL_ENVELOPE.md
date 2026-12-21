# Radial residual envelopes from the one-switch residues

## 1. Scope and input

This is an all-finite-\(k\) statement about the true equal-profit diagonal threshold-tree family, not about unrestricted sellers. It provides an analytic way to remove the radial coordinate from a lower-bound checkpoint when its hypotheses pass; it does not by itself prove an exterior cover, a diagonal milestone, or an unrestricted sharp value.

Fix \(m\ge1\) hazards \(a_j\in(0,1)\), \(r>0\), and a frozen comparison \(K>0\). In [TRUE-RADIAL, §§1–4](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/continuous/rate/TRUE-RADIAL.md), write
\[
 p_i=\sum_{j\le i}a_j,\quad P_i=\prod_{j\le i}(1-a_j),\quad
 A=p_m,\quad Q=1/P_m,\quad d_0=Q-1-A,\quad d_1=Q-1.
\]
In particular \(p_0=0,P_0=1\), \(d_0>0\), \(d_1>0\). The exact welfare-comparison residual is
\[
 D_K(r)=(1+r)Q+(d_0+d_1r)H(r)-K G(r);
\]
\(G(r)>0\), hence its sign is that of the odds minus \(K\).

TRUE-RADIAL §4 proves for every \(K>0\) that \(D_K(r)\) has a linear polynomial part of slope \(Q\) and simple-pole terms \(C_p/(r+p)\), where \(0\le p\le p_{m-1}\). The residue at zero is \(d_0 a_1>0\). The residues in increasing \(p\) order are positive, then possibly zero and negative, without a subsequent positive residue. In fact,
\[
 \operatorname{sign} C_p=
 \operatorname{sign}\{d_0-d_1p-K\nu(p)\}
\]
by the strictly positive prefactors in (9) of TRUE-RADIAL, even for a pole coordinate shared by several branches. Write \(p_+\) for the greatest \(p\) with \(C_p>0\); this exists since \(C_0>0\).

## 2. Envelopes at any radial anchor

For any fixed anchor \(r_0>0\), let \(D=D_K(r_0), B=D_K'(r_0)\) and \(S=Q-B=\sum_p C_p/(r_0+p)^2\). Then, for every \(r>0\) and \(\Delta=r-r_0\),
\[
 \boxed{\ D_K(r)\ \ge\ D+B\Delta+\frac{S\Delta^2}{r+t}\ } .                    \tag{1}
\]
Here use any \(t\ge p_+\) if \(S\ge0\), and any \(0\le t\le p_+\) if \(S<0\). The latter always permits \(t=0\).

Indeed, the exact identity
\[
 \frac1{r+p}=\frac1{r_0+p}-\frac{\Delta}{(r_0+p)^2}
              +\frac{\Delta^2}{(r_0+p)^2(r+p)}
\]
gives the exact remainder. In its coefficient, positive residues are multiplied by \(1/(r+p)\ge1/(r+p_+)\), and negative residues by \(1/(r+p)\le1/(r+p_+)\). In either case their contribution is at least the same signed residue over \(r+p_+\). Thus the coefficient is at least \(S/(r+p_+)\), regardless of the sign of \(S\). This quantity is at least \(S/(r+t)\) exactly in the two stipulated directions. No activation, hazard order, bound on \(m\), or stationarity at \(r_0\) is used. Taking \(B=0\) at a stationary own-odds anchor recovers the displacement argument in TRUE-RADIAL §5.

Multiplication of the right side of (1) by positive \(r+t\) produces the quadratic in \(\Delta\)
\[
 Q\Delta^2+\{D+(r_0+t)B\}\Delta+(r_0+t)D.                       \tag{2}
\]
Its sign on a rational radius interval is tested exactly by the two endpoints and the vertex when in the interval; for the halfline use the vertex clamped to \(\Delta\ge-r_0\). Testing the closed endpoint gives a valid sufficient condition for \(r>0\), even when \(t=0\). This tests a lower **envelope**, so failure proves no sign for the actual residual. It also handles \(S<0\) on positive intervals, but the simple envelope with \(t=0,S<0\) cannot certify the whole halfline: it tends to \(-\infty\) at zero. For a whole-halfline check one can choose a sufficiently small positive anchor so \(S>0\) by the positive zero pole. In practice a near-stationary anchor is usually tighter.

For \(S\ge0\) an explicit lower bound for the minimum is
\[
 \inf_{r>0} D_K(r)\ \ge\ D-(r_0+t)(\sqrt Q-\sqrt S)^2.
\]
To see this, write \(X=r+t\), \(X_0=r_0+t\); the right side of (1) becomes \(D-X_0(Q+S)+QX+SX_0^2/X\). The displayed value is the minimum over \(X>0\) for \(S>0\) and the infimum for \(S=0\). The envelope itself reaches this unrestricted value when \(X_0\sqrt{S/Q}>t\); otherwise its infimum over the physical halfline is the limit at \(r=0\). Formula (2) removes the need for square-root arithmetic.

### Interval boxes rather than exact hazard points

If \(D\ge D_{\rm lo}\), \(B\in[B_{\rm lo},B_{\rm hi}]\), \(S\ge S_{\rm lo}\ge0\) uniformly over a hazard box, and \(t\ge p_+\) uniformly, then the right side of (1) has the uniform lower bound with \(D,B,S\) replaced by \(D_{\rm lo}, B_*, S_{\rm lo}\), where \(B_*=B_{\rm lo}\) for \(\Delta\ge0\) and \(B_*=B_{\rm hi}\) for \(\Delta\le0\). This is checked by splitting the radial interval at \(r_0\) and using the two corresponding quadratics. Their leading coefficients are \(B_*+S_{\rm lo}\), not necessarily the exact positive \(Q\); check an interior vertex only when this coefficient is positive. This combines enclosures of the true value and first radial derivative at **one** anchor instead of interval differentiation over the full radial variable.

## 3. A sign cutoff cheaper than computing the residues

The trivial upper cutoff is \(\min(p_{m-1},d_0/d_1)\). Here is a stricter, piecewise-linear cutoff that uses only the hazards, not the entire tree. For \(p\in[0,p_{m-1}]\), as in TRUE-RADIAL §§2–3, let the active edge gains \(g_j(p)\) have ranks \(p_j<p\), and set
\[
 \Lambda(p)=\sum_{p_j<p}g_j(p)(2-P_{j-1}).
\]
Each \(g_j\), extended as zero for \(p\le p_j\), is continuous, nonnegative, and piecewise affine with nonnegative slope. Thus \(\Lambda\) is also continuous and nondecreasing. One has
\[
 \nu(p)\ge\Lambda(p).                                             \tag{3}
\]
For an interior point \(p\) in its step, apply TRUE-RADIAL equations (4)–(6) with external pole \(p\), \(c=1\) and \(v=\nu(p)\), writing \(Q_{\mathrm{sec}}(b)=(\varphi(p)-\varphi(b))/(p-b)\) for the secant to distinguish it from \(Q=1/P_m\). In equation (5) each square bracket is at least \(1\), because \(Q_{\mathrm{sec}},\varphi'\ge0\) and \(0\le w_j<1\). Hence on step \(i\), \(\varphi'\ge\sum_j g_j'=1-P_i\). Each immediate child of rank \(j\) has \(b_j(p)=p_j-g_j(p)\ge p_{j-1}\), since \(g_j(p)\le a_j\). The secant on \([b_j(p),p]\) is therefore at least \(1-P_{j-1}\). By (4) at \(b=p\), \(\nu(p)=l(p)+\sum_{p_j<p}g_j(p)Q_{\mathrm{sec}}(b_j(p))\), proving (3). At a breakpoint use continuity of \(\nu\) (TRUE-RADIAL §3.3), \(\Lambda\), and the limit from the left; \(p=0\) is immediate.

In particular, take \(c=\min(p_{m-1},d_0/d_1)\), and let \(L(p)=d_0-d_1p-K\Lambda(p)\). The function \(L\) is strictly decreasing, with \(L(0)>0\). If \(L(c)\ge0\), take \(t=c\). Otherwise take \(t\) equal to the unique root of \(L\) in \((0,c)\). Every positive-residue pole is \(\le t\), since (3) makes \(L\) an upper bound for the sign expression on this interval and \(d_0-d_1p<0\) when \(p>d_0/d_1\). For rational hazards and \(K\), the computation consists of at most \(m\) piecewise-linear evaluations and exact linear interpolation on the segment containing the root.

## 4. Replay

Run the paired standard-library Fraction checker without disabling assertions. It reconstructs the rank tree independently of the residue and envelope arguments, computes the signed residues by expanding all path products and matches the first radial derivative exactly. It checks the sign cutoff against actual residues, both signs of \(S\), direct-vs-envelope values and the quadratic conversion. These finite cases are consistency checks; (1)–(3) are analytic.
