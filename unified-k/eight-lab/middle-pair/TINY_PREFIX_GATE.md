## Tiny-prefix analytic gate

We justify the checker’s shortcut when all three prefix hazards and the extended argument are at most \(\epsilon=1/1000\), even without the activation lower bound on \(D\). Let \(r\in[19/1000,15/64]\), \(0\le D\le r\), and write \(Q_i=r+p_i+s\).
For \(i\le3\) and any \(\xi\in[0,\epsilon]\), let \(B_{i,j}=Q_i(\xi)^j n_i^{(j)}(\xi)/j!\), \(0\le j\le3\). The \(B\) are the exact normalized Taylor coefficients of the checker. We will prove bounds at every recursion level, preserving positivity of \(B_{i,3}\).

The child argument \(h_j(1-\xi)\) lies in \([0,\epsilon]\), and the transformed step slope \(\ell=Q_i h_j/Q_{\mathrm{child}}\) satisfies
\[
0\le \ell\le(1+(i+1)\epsilon/r)\epsilon\le 23/19000<1/800.
\]
For a fixed child, write \(g=a_j-h_j(1-\xi)\ge0\) and
\(q=g/Q_i\). The \(j\)-th child contribution to the parent normalized cubic coefficient is exactly
\[
(h_j-q)\sum_{m=0}^2 \ell^m B_{j-1,m}-q\ell^3 B_{j-1,3}.
\]

Indeed the factor is \((q+h_j\eta)/(1+\eta)\), and the child transforms \(\eta\mapsto-\ell\eta\).

For the tiny gate, \(h_j\ge a_j(1-\epsilon)^2\), while \(g\le a_j[1-(1-\epsilon)^3]\le3\epsilon a_j\). Thus \(q\le 3 a_j/19\), \(h_j-q\ge (4/5)a_j\), and also \(q\le h_j\). For each child we have \(0\le B_{0}\le 1+.003\), \(|B_1|\le2\), \(|B_2|\le2\), and \(|B_3|\le2\). To prove these bounds inductively, the constant bound follows from LAST-SPLIT (3), and the remaining ones follow directly using the parent baseline coefficients \(\pm D/Q_i\) of absolute value at most 1 and each child increment bounded by
\(h_j[1.003+2\ell+2\ell^2+2\ell^3]\le(101/100)h_j\), for orders \(1,2,3\). This follows from the alternating coefficient formula for \((q+h_j\eta)/(1+\eta)\), since every coefficient has absolute value at most \(h_j\). Summing \(\sum h_j\le3\epsilon\) gives \(1+.00303<2\).

To bound the signed sum in the cubic child formula from below, a generic \(B_0\ge0\) does not suffice. Instead exploit affinity in \(D\). At \(D=0\), \(B_0\ge1\) by LAST-SPLIT (2) and nonnegative child gain; hence
\(\sum_{m=0}^2\ell^m B_m\ge1-2\ell-2\ell^2\ge99/100\),
and with \(q\le(3/19)a_j\), \(\ell\le1/800\), the entire child cubic term is nonnegative. At \(D=r\), use \(B_0\ge0\), \(|B_j|\le2\) and \(h_j\le a_j\), to bound the negative child cubic terms below by \(-2a_j(\ell+\ell^2+\ell^3)\ge-(3/1000)a_j\); the parent baseline \(D/Q_i\ge 19/23\) dominates the total \(9/10^6\). Since all normalized coefficients are affine in \(D\), this proves nonnegativity on \([0,r]\). The only degenerate \(D=0\), all hazards zero case allows equality, which is enough for the proof.

The simple strict comparisons above can also be replayed with exact rationals. In particular \((1+.004/.019)/1000=23/19000<1/800\); \((999/1000)^2-3/19>4/5\); \((1+.003)+2/800+2/800^2+2/800^3<101/100\).
