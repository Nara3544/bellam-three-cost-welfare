# A finite Bernstein certificate for Bellam's three-cost conjecture

*Computer-assisted proof. Exact integer replay: verify.py (Python 3 standard library). Source: S. Bellam, “Improved Welfare Bounds for Buyer-Offering with a Reserve in Bilateral Trade”, arXiv:2612.03036v2, Appendix B, especially Proposition 11.*

## 1. The constant as an infimum

Write \(\alpha=1-A/B,\ \beta=1-B,\ a=1-\alpha,\ b=1-\beta,\ p=ab=A\). The three probabilities are \(p,\alpha b,\beta\); write \(q=\alpha b\). All are strictly positive. Let
\[
K=\inf_{0<\alpha,\beta,x<1}
\frac{1+m_x\left(\frac{\alpha x}{1-x}
              +\frac{\beta x}{1-x+\alpha x}\right)}
{p(\alpha+\beta)x},\qquad
m_x=1-p-p(\alpha+\beta)x .
\]
In this formula and all similar infima the parameters in the fraction, including \(p\), vary. To see that this is exact, take the high buyer value as unit, the middle seller cost \(d=1-ax\), the upper cost \(e=1-px\), and low buyer value \(1-x\). Then \(0<1-x<d<e<1\), \(p(1-(1-x))=b(1-d)=1-e\), \(m_x=qd+\beta e>0\). In these units \(U_1=p\alpha x,\ U_2=p\beta x\) in Bellam's expression following Proposition 11. Conversely every member of this diagonal family with positive low buyer value admits this parametrization (rescale the high value to 1, take \(x=(1-d)/a\)). Thus \(K=\inf(1/\lambda_h-1)\). Set \(\lambda=1/(1+K),\ \rho=1-\lambda\): this \(\rho\) is precisely the infimum of the diagonal-family welfare ratios, without asserting that a rounded numerical optimizer is exact.

The fraction is at least \(1/[p(\alpha+\beta)x]>1/2\). Taking \((\alpha,\beta,x)=(1/6,1/4,7/8)\) gives \(K\le38653/6825<17/3\). Only the interval \(0\le K\le17/3\) and the defining diagonal inequalities are needed for the lower bound. No solution of first-order conditions is needed.

## 2. Two explicit polynomial certificates

The following statements are checked by the companion file. Every variable of each polynomial ranges over the **closed** unit cube.

**I.** Use variables \(\alpha,\beta,V,z\), set
\[
m=\beta(1-bV)+\alpha b(1-V)(1-az).
\]
For every \(K\in[0,17/3]\),
\[
I_K=a(1-V)(1-z)\bigl[1+\alpha z-K\beta b V(1+2\alpha z)\bigr]
 + m\beta V(1-az)\ \ge0.
\]
Indeed \(I_K\) is nonincreasing in \(K\) and \(3I_{17/3}\) is certified by 40 nonnegative Bernstein boxes.

**G.** Use variables \(\alpha,\beta,x,t\), and put
\[
y=xt,\quad X=1-x,\quad D=1+\alpha x-y,\quad T=1-x+\alpha y,
\quad E=1-x+\alpha x,\quad M=1-p-p(\alpha x+\beta y).
\]
Then
\[
G_K=[1-Kp(\alpha x+\beta y)]XDT
  + M(\alpha xDT+\beta yXE)
  -Kp\beta y\alpha(x-y)XT\ \ge0.
\]
The interval for \(K\) is as above, with the additional diagonal hypothesis from §1. On 40 boxes \(3G_{17/3}\) has nonnegative coefficients, which suffices since \(G_K\) is nonincreasing in \(K\). On the 9 remaining boxes, their \(t\)-interval ends at 1 and the Bernstein coefficient sequences along \(t\) are nonincreasing both for \(3G_0\) and for \(3G_{17/3}\). By affinity the same derivative sign holds for \(G_K\), so the minimum for fixed other coordinates is at \(t=1\). There \(D=T=E\), and
\[
G_K|_{t=1}=X E^2\left[
1-Kp(\alpha+\beta)x
 +m_x\left(\frac{\alpha x}{X}+\frac{\beta x}{E}\right)\right]\ge0
\]
in the open cube by §1, and on its boundary by continuity of the **polynomial**, not of a potentially singular quotient.

Verification algorithm: for a polynomial \(\sum_j c_j z^j\) of coordinatewise degrees at most \(n\), the tensor Bernstein coefficients on the full cube are
\[
B_i=\sum_{j\le i} c_j\prod_{k=1}^4
\frac{\binom{i_k}{j_k}}{\binom{n_k}{j_k}} .
\]
This follows by expanding each monomial in the Bernstein basis using the binomial theorem. The basis is nonnegative and sums to 1, and derivatives have coefficients given by forward differences times the positive degree and inverse interval width. The replay multiplies all coefficients by \(\prod_k n_k!\) to use only integers. It bisects cyclically in the listed coordinate order, applying the univariate midpoint de Casteljau recurrence to each tensor fiber, with one common extra factor \(2^{n_k}\) on each child. Both children must pass; unresolved boxes at depth 16 abort. The degree vectors for \(I,G\) are \((3,3,2,2),(5,3,4,3)\), respectively. The file does not import a CAS, use tolerances, or assume a numerical maximum.

## 3. Elementary two-cost corollary and the mass bound

Write
\[
n_{p,m}(r)=
\begin{cases}\max(0,K-m/(pr)),&r>0,\\ 0,&r\le0.\end{cases}
\]
For \(0<C<1,\ 0<c<H,\ m\ge(1-C)c\), let \(\chi=H-(H-c)/C\). Then
\[
 (1-C)(H-c)n_{C,m}(\chi)\le H. \tag{A}
\]
If the positive part vanishes this is immediate. Otherwise put \(V=(H-c)/(CH)\in(0,1)\). Divide certificate I at \(\alpha=z=0,\ b=C\) by \(1-V\). This gives
\[
(1-C)CV\left[K-\frac{(1-C)(1-CV)}{C(1-V)}\right]\le1,
\]
which proves (A) since \(c/H=1-CV\), \(\chi/H=1-V\).

Now return to the original seller with costs \(0,c,1\), \(m=qc+\beta\), and write \(g(u)=u-(u-c)/a\). On the low interval \(N(r)/\lambda=n_{p,m}(r)\). For \(c\le u\le1\) put
\[
\psi_m(u)=K-\frac{m-q(u-c)n_{p,m}(g(u))}{bu-qc}.
\]
The denominator is \(pc+b(u-c)>0\). By (A) with \(C=a,\ H=u,\ m'=m/b\ge\alpha c\), multiplying by \(b\), we have \(q(u-c)n_{p,m}(g(u))\le bu\) (also immediate at \(u=c\)). Since \(m+bu-qc=bu+\beta\), this gives \(\psi_m(u)\le K+1=1/\lambda\). Also \(N(c)/\lambda\le K\); hence \(N(1)\le1\). The recurrence for the upper interval can be written
\[
N(r)/\lambda=\max\{0,\sup_{c\le u\le r}\psi_m(u)\},\qquad c\le r\le1,
\]
because \(\psi_m(c)=K-m/(pc)\). The functions are continuous, including at nonpositive low thresholds, so there is no omitted atom or endpoint contribution.

## 4. Main inequality (9)

Fix \(1<v\le h=(1-cb)/\beta\). Divide prices by \(v\), and write \(d=c/v,\ e=1/v\). Then \(0<d<e<1\), and \(g_2(v)/v=(e-\beta)/b\in[d,e)\). Set \(M=qd+\beta e\) and let \(n=n_{p,M}\). For each \(s=u/v\in[d,(e-\beta)/b]\) write
\[
w=1-\frac{1-d}{a},\quad
w_s=s-\frac{s-d}{a},\quad
\psi=K-\frac{M-q(s-d)n(w_s)}{bs-qd}.
\]
By the preceding recurrence, it is enough to verify
\[
q(1-d)n(w)+\beta(1-e)\max(0,\psi)\le1 \tag{B}
\]
for **each** such \(s\). There is no assumption that the supremum is at its right endpoint. For fixed \((\alpha,\beta,d,s)\), decreasing \(e\) to \(\beta+bs\) weakly decreases \(M\), increases both \(n\) values, and weakly increases the two nonnegative factors of the second product. The required inequality therefore need only be checked at \(e=\beta+bs\). This is feasible: \(d\le s<1\) implies \(s<e<1\). If \(\psi\le0\), (A) with \(C=a,m'=M/b,H=1,c'=d\), multiplied by \(b\), bounds the first term by \(b<1\). Hence take \(\psi>0\).

**Inactive first term.** If \(n(w)=0\) and \(n(w_s)=0\), then
\[
\psi\le K-\beta e/(bs),
\]
since \(M\ge\beta e\), \(0<bs-qd\le bs\). Apply (A) for the seller \(C=b\), \(c'=e,H=1,m'=\beta e\), noting \(\chi=s\), to prove (B). If instead \(n(w_s)>0\), set \(V=1-s,\ z=(s-d)/(as)\). Then \(0\le z<1\), \(w_s=s(1-z)\), \(bs-qd=ps(1+\alpha z)\), \(q(s-d)=p\alpha sz\), and the \(m\) of certificate I equals \(M\). Thus
\[
\beta(1-e)\psi=
\frac{\beta b V K(1+2\alpha z)}{1+\alpha z}
-\frac{\beta V M(1-az)}{a(1-V)(1-z)(1+\alpha z)} .
\]
The slack in (B) times the positive denominator \(a(1-V)(1-z)(1+\alpha z)\) is exactly \(I_K\).

**Active first term.** If \(n(w)>0\), then \(w_s\ge w>0\) because \(s\le1\), so both low positive parts are active. Set \(x=(1-d)/a,\ y=(1-s)/a,\ t=y/x\). Here \(0<y\le x<1\). Use certificate G's notation. Then \(w=X,\ w_s=T,\ bs-qd=pD,\ q(s-d)=p\alpha(x-y)\), \(q(1-d)=p\alpha x,\ \beta(1-e)=p\beta y\), \(M=1-p-p(\alpha x+\beta y)\). Consequently the left-hand side of (B) is
\[
p\alpha x\left(K-\frac M{pX}\right)
+p\beta y\left[
K-\frac M{pD}
+\frac{\alpha(x-y)}D\left(K-\frac M{pT}\right)\right].
\]
All canceled factors are positive: \(p,X,T>0\), \(D\ge1-y>0\). Since \(T+\alpha(x-y)=E\), the slack times \(XDT\) is \(G_K\). This proves (B), hence (9).

## 5. Inequality (10) and the conclusion

For \(v>h\) write \(w=v-(v-1)/p\). If \(n_{p,m}(w)=0\) there is nothing to prove. Otherwise put \(c'=v-(v-1)/b\). Then \(0<w<c'<c\), and \(v=(1-bc')/\beta\). Replace the middle cost by \(c'\), so \(m'=qc'+\beta<m\). For that seller \(g(v)=w\), \(g_2(v)=c'\), and the left-hand side of (10), divided by \(\lambda\), is bounded by
\[
q(v-c')n_{p,m'}(w)+\beta(v-1)n_{p,m'}(c')\le v.
\]
The comparison uses monotonicity in both argument and mean; the inequality is (9) on its boundary for the modified seller. This verifies (10).

The three hypotheses of Bellam, Proposition 11, are now verified for the exact diagonal infimum. Its conclusion is the three-cost case of Conjecture 8. The argument gives an exact variational characterization, not a proof of any particular rounded optimizer or decimal expansion. No division by a limiting zero on the closed Bernstein cubes is required. Sellers with coincident costs or zero probabilities reduce to the one- or two-cost case via (A) or Bellam's Theorem 2; translating a positive lowest cost down to zero and rescaling are as in the original paper.
