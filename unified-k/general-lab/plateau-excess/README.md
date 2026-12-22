# Plateau excess: §9 audit and a piecewise-affine supersolution

**Scope.** This note independently checks new §9 of
[aggregate-low-two](../aggregate-low-two/README.md) against the retained-set
conventions in [stopped-low-two](../stopped-low-two/README.md), then bounds the
excess \(X(t)=n_K(t)-N\), where \(N=n_K(b)\). It writes no welfare conclusion:
the displayed sellers are not claimed to be attaining, minimizing, or welfare
counterexamples.

Status labels: `[EXACT]` = proved and replayed with exact rational arithmetic;
`[CONDITIONAL]` = proved only under the stated inherited hypothesis;
`[OPEN]` = not settled here. The small rational edge fixtures use \(k=4\) and
large \(K\) deliberately; they are algebra tests, not nine-cost-cap examples.

## 1. Notation and the two different denominators

Use the unnormalized conventions of stopped-low-two:
\[
E(v)=\sum_i f_i(v-c_i)^+,\qquad g_i(v)=f_i(v-c_i)^+,\qquad
M=\sum_i f_ic_i,\qquad h=\frac M{qK}.
\]
Exactly two positive ranks \(c=c_1<b=c_2\) are inactive at the root; ranks
\(i\ge3\) are live. Put
\[
q=f_0,\quad p=f_c,\quad s=f_b,\quad F=F(b)=q+p+s,\quad W=pc+sb,
\]
\[
A=bF-W=qb+p(b-c)>0,\qquad B(v)=Fv-W=A+F(v-b),
\]
\[
G(v)=\sum_{i\ge3}g_i(v),\qquad L(v)=\sum_{i=1,2}g_i(v)n_K(\theta_i(v)).
\]
For \(v>b\), high contact gives the low-cutoff formulas of aggregate-low-two,
and
\[
\boxed{E(v)=B(v)+G(v).}
\]
Here \(L\) is the unnormalized low numerator, not \(E/q\). Also put
\[
L_{\max}=(\sqrt{KA}-\sqrt M)^2,\qquad
L_{1\max}=(\sqrt{Kqc}-\sqrt M)^2.
\]
Since \(A>qc>M/K\), \(L_{1\max}\le L_{\max}\). The regime split in
aggregate-low-two §3 therefore gives the sharper affine low bound
\[
\boxed{L(v)\le L_{\max}+sN(v-b)\qquad(v>b).} \tag{1}
\]
Indeed, the c-regime bound is \(L_{1\max}+sN(v-b)\), the b-positive bound is
\(L_{\max}\), and the b-zero charge is zero. This replaces the previous
regime-free allowance \(L_{\max}+sN(1-b)\) by an allowance affine in \(v-b\).

## 2. Verdict on aggregate-low-two §9

### 2.1 Selected nonplateau edges

Assume the inherited high-contact/live-cutoff placement and existence of a
maximizing argument. If a live edge has cutoff \(t\ge b\) and \(n_K(t)>N\),
choose \(v\le t\) with \(\psi(v)=n_K(t)\). Then \(v>b\): otherwise
\[
n_K(t)=\psi(v)\le n_K(v)\le n_K(b)=N,
\]
a contradiction. Moreover \(n_K(v)=n_K(t)\), because \(v\le t\) and the raw
value at \(v\) is included in the running maximum at \(v\). Thus every expanded
argument has zero running-max gap. At \(t=b\), and at any later cutoff with
\(n_K(t)=N\), §9 stops instead and needs no selected argument. `[EXACT]`

The tree is finite without an additional convergence hypothesis. For an active
rank-\(i\) edge, the adverse-cutoff construction gives \(\theta_i(v)<c_i\).
Hence a selected child has value \(v_{\rm child}\le\theta_i(v)<c_i\). Any live
outgoing rank \(j\) at that child satisfies \(c_j<v_{\rm child}<c_i\), so
\(j<i\). Live rank strictly decreases along every expanded edge. `[EXACT]`

### 2.2 The two identities are correct under those hypotheses

Let \(R\) contain the external root and the expanded occurrences, with root
weight one and
\[
w_{\rm child}=w_{\rm parent}\frac{g}{E(v_{\rm child})}.
\]
Let \(P(v)\) be the sum of live gains stopped because their cutoff score is
\(N\), and \(G(v)\) the sum of all outgoing live gains. Summing the external
root equation and the gap-free nonroot node equations cancels every expanded
edge term. Plateau edges remain as \(NP(v)\), and inactive edges remain as
\(L(v)\). The external root contributes no retained local source. Therefore
\[
\boxed{
S=\sum_{v\in R}w_v\big[L(v)+NP(v)\big]
 +\sum_{v\in R\setminus\{\mathrm{root}\}}w_v\big[KE(v)-M\big].
} \tag{2}
\]
The same weight recursion gives the exact flow identity
\[
\boxed{
\sum_{v\in R}w_v(G(v)-P(v))
 =\sum_{v\in R\setminus\{\mathrm{root}\}}w_vE(v).
} \tag{3}
\]
Substituting (3) into (2) yields §9's second display:
\[
\boxed{
S=\sum_{v\in R}w_v\big[L(v)+NG(v)\big]
 +\sum_{v\in R\setminus\{\mathrm{root}\}}w_v\big[(K-N)E(v)-M\big].
} \tag{4}
\]
For a nonroot \(v>b\), \(E(v)=B(v)+G(v)\), so its summand in (4) is exactly
\[
L(v)+KG(v)+(K-N)(Fv-W)-M. \tag{5}
\]
Thus §9 is **proved conditionally**, not refuted. No sign assumption on
\(K-N\), rationality of \(v\), or knowledge of the plateau classification is
used in (2)–(5). `[CONDITIONAL]` If maximizer existence is not inherited,
monotonicity alone does not supply it; in that reading §9 is not a standalone
unconditional proof.

### 2.3 Edge cases and limits of the claim

| Case | Result |
|---|---|
| \(t=b\) or a later \(n_K(t)=N\) | Stop exactly; no maximizer or child weight is needed. |
| Expanded nonplateau edge | The selected argument is strictly above \(b\), so the audit's boundary terms at \(v\le b\) are eliminated. |
| Irrational maximizer | Admissible: (2)–(5) are algebraic in \(E(v)\), gains, and weights; no rational approximant is substituted. Existence itself remains inherited. |
| \(K=N\) or \(K<N\) | The identities are unchanged; the excess certificate below also handles both signs. |
| Nonmaximizing cutoff placement | Not covered. A gap term \(E(v)(n_K(v)-\psi(v))\) is required. |
| Root at \(v=1\) | The external raw-root equation is used. Treating the root as an envelope-selected node outside the engine domain would add a separate root gap. |
| Arbitrary selection | Uniform control over all selections is still not proved by §9. |

An exact nonmaximizing example is the four-cost seller
\[
c=(0,\tfrac14,\tfrac12,\tfrac34),\qquad
f=(\tfrac18,\tfrac18,\tfrac12,\tfrac14),\qquad K=60.
\]
At \(v=7/16\), the low-prefix running maximum is \(60\), while the raw source
is \(54\) and \(E(v)=5/64\). The omitted gap is therefore exactly
\[
E(v)(n_K(v)-\psi(v))=\frac5{64}(60-54)=\frac{15}{32}.
\]
This confirms why §9's last restriction is necessary. `[EXACT]`

## 3. Exact replay coverage

The verifier reproduces both identities and (5) on the three nine-cost sellers.
Pair-nine and capped-nine-peak use zero-width exact engine intervals and assert
zero gap at every nonroot node. Nine-sign is explicitly only an algebraic
recursive replay because its live-region exact engine is intractable; it is not
presented as a new engine verification.

| seller | nodes | plateau edges in replay | \(S\) used | identity check |
|---|---:|---:|---:|---|
| pair-nine | 33 | 0 | 0.775973240112809 | exact engine, zero gap |
| capped-nine-peak | 64 | 0 | 0.0000903856800269154 | exact engine, zero gap |
| nine-sign | 64 | 0 | 0.0753976365110052 | algebraic recursive only |

Consequently those replays do **not** exercise a positive \(P(v)\). The
following exact rational fixture does exercise the new root stop rule.

Take
\[
c=(0,\tfrac14,\tfrac12,\tfrac{63}{100}),\qquad
f=(\tfrac18,\tfrac18,\tfrac12,\tfrac14),\qquad M=\frac{351}{800}.
\]
For \(K=1404/25=128M\), the low-prefix derivative quadratic has the rational
root \(x_0=1/8\). Since \(Y=3/16<c/r=1/4\), the low-two root ordering identifies
this as \(x_-\), not \(x_+\); the negative sign at \(Y\) and \(N\ge K\) then give
the flat running maximum through \(b\). Thus \(N=n_K(b)=K=1404/25\). The root cutoffs are
\(\theta_1(1)=\theta_2(1)=0\) and \(\theta_3(1)=38/75\), with live gain
\(37/400\). On \(1/2<v\le38/75\),
\[
\theta_1(v)=0,\qquad \theta_2(v)=\frac32-2v,\qquad
E(v)=\frac34v-\frac9{32},
\]
and \(n_K(\theta_2(v))=N\). The raw source is
\[
\psi(v)=K+\frac{-M+N\,s(v-b)}{E(v)}\le N.
\]
The last inequality is exact on the whole interval: with \(x=v-b\),
\[
(N-\psi(v))E(v)=(N-K)(A+Fx)+M-Nsx,
\]
whose linear numerator is nonnegative at \(x=38/75-1/2=1/150\) and has
nonpositive slope. Since the running maximum is already \(N\) at \(b\),
\(n_K(38/75)=N\). Section 9 stops the only live root edge, so \(R\) is just the
root, \(P(1)=G(1)=37/400\), and both identities give
\[
S=N\frac{37}{400}=\frac{12987}{2500}.
\]
At \(v=33/64\), the same formula gives raw \(=N\), an exact gap-free catch-up
endpoint. `[EXACT]`

Changing only \(K\) to \(3744/25\) gives the rational \(N>K\) edge case:
the root is \(x_0=5/32\), with \(Y=29/128<c/r=1/4\), so again \(x_0=x_-\).
Here \(N=4368/25\), \(N-K=624/25>0\), and the same root cutoff \(38/75\)
is again exactly on the plateau. Both identities give
\(S=10101/625\). `[EXACT]`

Finally, a separate **synthetic algebraic fixture** (not a seller and not
engine evidence) has both root and nonroot plateau terms. It replays (2)–(5)
exactly for \((K,N)=(5,2)\) and \((2,3)\), covering both signs of \(K-N\) and a
positive nonroot \(P\). A canonical engine replay with positive nonroot \(P\)
remains untested here; the general nonroot algebra is proved above. `[EXACT]`
for the fixture, `[OPEN]` for that additional engine coverage.

## 4. Excess recursion and the cancellation

At a gap-free selected argument \(v>b\), write \(X=n_K-N\) on every live
cutoff. Splitting the low and live terms and using \(E=B+G\) gives
\[
\boxed{
E(v)X(v)=H(v)+\sum_{i\ge3}g_i(v)X(\theta_i(v)),
} \tag{6}
\]
where
\[
H(v)=L(v)+KG(v)+(K-N)B(v)-M.
\]
This is the pointwise counterpart of (5). A more useful shift is
\(Y(v)=n_K(v)-K=X(v)+K-N\). Then \(N\) disappears from the local recursion:
\[
\boxed{
E(v)Y(v)=L(v)+KG(v)-M+\sum_{i\ge3}g_i(v)Y(\theta_i(v)).
} \tag{7}
\]
The cancellation \(E=B+G\) is what lets a monotone upper function for \(Y\)
absorb all live-child terms into \(G(v)\phi(v-b)\), leaving only the
low-prefix denominator \(B(v)\).

### 4.1 One affine certificate in \(x=v-b\)

For \(0\le x\le1-b\), define
\[
\gamma=\frac{G(1)}{1-b}.
\]
For every live cost \(c_i>b\) and \(v=b+x\le1\),
\[
(v-c_i)^+\le\frac{1-c_i}{1-b}x,
\]
so \(G(v)\le\gamma x\). Together with (1), this gives
\[
L(v)+KG(v)-M\le R_0+R_1x,\qquad
R_0=L_{\max}-M,\quad R_1=sN+K\gamma. \tag{8}
\]
Choose
\[
u=\max\!\left(N-K,\frac{R_0}{A}\right),\qquad
\lambda=\max\!\left(0,\frac{R_1-Fu}{A}\right),\qquad
\phi(x)=u+\lambda x. \tag{9}
\]
Then \(u\ge N-K\), \(\lambda\ge0\), and for every \(x\ge0\),
\[
\begin{aligned}
&(A+Fx)\phi(x)-(R_0+R_1x)\\
&\quad=(Au-R_0)+(A\lambda+Fu-R_1)x+F\lambda x^2\ge0.
\end{aligned} \tag{10}
\]

**Supersolution theorem.** Under the low-two/high-contact hypotheses, for
every \(t\ge b\) in the canonical envelope domain (and for raw arguments
through \(v=1\) by the same algebra),
\[
\boxed{Y(t)\le\phi(t-b),\qquad
X(t)\le K-N+u+\lambda(t-b).} \tag{11}
\]
The right side is nonnegative: at \(x=0\) it is \(K-N+u\ge0\), and
\(\lambda\ge0\). `[EXACT]`

*Proof.* For a raw argument \(z\le b\), \(n_K(z)\le N\), hence
\(Y(z)\le N-K\le\phi(0)\). For a raw argument \(v>b\), active child cutoffs satisfy
\(\theta_i(v)<c_i<v\), so induction on the strictly lower cost prefix applies.
If a child cutoff is at most \(b\), its \(Y\) is at most \(N-K\le\phi(0)\);
otherwise its \(Y\) is bounded by the induction hypothesis. Since \(\phi\) is
nondecreasing, every live child term is at most \(g_i(v)\phi(v-b)\). Using
(7), (8), and \(E=B+G\),
\[
E(v)\big(\psi(v)-K-\phi(v-b)\big)
\le R_0+R_1x-B(v)\phi(x)\le0.
\]
For \(z\le b\), \(\psi(z)\le N\le K+\phi(0)\). Taking the running maximum and
positive clip proves \(n_K(t)\le K+\phi(t-b)\), hence (11). The argument uses
no maximizer existence and no sign case for \(K-N\). \(\square\)

Because \(E(t)\ge A+F(t-b)\), the same certificate has an affine-in-\(E\)
form (extending the last affine piece if necessary):
\[
Y(t)\le u+\lambda\frac{E(t)-A}{F},\qquad
X(t)\le K-N+u+\lambda\frac{E(t)-A}{F}. \tag{12}
\]
The \(x\)-form is sharper because \(E(t)\ge A+Fx\).

### 4.2 Genuine piecewise-affine certificate

The global secant \(G(v)\le\gamma x\) can be removed. Split
\([0,1-b]\) at every live-cost offset \(c_i-b\). On piece
\(I_j=[x_j,x_{j+1}]\), write \(x=x_j+y\). Positive-part gains are continuous
at the knots, so there are exact constants \(G_j,\Gamma_j\) with
\[
G(b+x)=G_j+\Gamma_jy,\qquad B(b+x)=B_j+Fy,\quad B_j=A+Fx_j.
\]
Using (1), define
\[
R_{j0}=L_{\max}-M+sNx_j+KG_j,\qquad R_{j1}=sN+K\Gamma_j.
\]
Propagate a required left value \(q_j\), starting with \(q_0=N-K\), and choose
\[
u_j=\max\!\left(q_j,\frac{R_{j0}}{B_j}\right),\qquad
\lambda_j=\max\!\left(0,\frac{R_{j1}-Fu_j}{B_j}\right).
\]
On the piece put \(\phi_j(x_j+y)=u_j+\lambda_jy\), and propagate
\(q_{j+1}=u_j+\lambda_j(x_{j+1}-x_j)\). The exact check is
\[
\begin{aligned}
&(B_j+Fy)(u_j+\lambda_jy)-(R_{j0}+R_{j1}y)\\
&\quad=(B_ju_j-R_{j0})+(B_j\lambda_j+Fu_j-R_{j1})y+F\lambda_jy^2\ge0.
\end{aligned} \tag{13}
\]
The propagated \(q_j\) makes the resulting left-continuous function
\(\phi_{\rm pw}\) nondecreasing, including any upward jump at a knot. The same
induction as in §4.1 therefore proves, on the canonical cutoff domain,
\[
\boxed{Y(t)\le\phi_{\rm pw}(t-b),\qquad
X(t)\le K-N+\phi_{\rm pw}(t-b).} \tag{14}
\]
This is a piecewise-affine supersolution in \(v-b\), with exact affine gain on
every piece rather than a global secant. Composing the nondecreasing extension
with \(x\mapsto(E(t)-A)/F\) gives the corresponding piecewise-affine
\(E(t)\)-form. `[EXACT]`

Any minimum of independently certified upper functions is also valid. Thus, if
a previous score ceiling \(n_K(t)\le C\) is available, one may use the
piecewise-affine bound
\[
\overline X_C(t)=\min\{K-N+\phi_{\rm pw}(t-b),\ C-N\},
\]
with slack over that ceiling
\[
(C-N)-\overline X_C(t)=\max\{0,C-K-\phi_{\rm pw}(t-b)\}.
\]
For \(C=K+1\), this is \(\max\{0,1-\phi_{\rm pw}(t-b)\}\). This ceiling is
**conditional**, not universal. In the small \(K=60\) gap example, at
\(v=17/32\) the exact raw value is \(64\) (with \(E=15/128\) and the b-child
score \(60\)), so \(n_K(v)\ge64>61=K+1\).

## 5. Root score bound and quantified slack

For root live cutoffs \(t_i=\theta_i(1)\ge b\) and gains
\(g_i=f_i(1-c_i)\), (14) gives the direct external-score bound
\[
\boxed{
S\le U_{\rm pw}:=L(1)+\sum_{i\ge3}g_i
 \big[K+\phi_{\rm pw}(t_i-b)\big].
} \tag{15}
\]
No plateau classification or retained-tree weight estimate enters (15). For
the single affine certificate (9), this becomes
\[
U_{\rm glob}=L(1)+(K+u)G(1)+\lambda T,\qquad
T=\sum_{i\ge3}g_i(t_i-b). \tag{16}
\]
All three displayed sellers have \(L(1)=0\) exactly.

The following values use directed rational enclosures for \(N\) and the square
roots. Specifically, the certificate constants use \(N_{\rm hi}\) and
\(L_{\max,\rm hi}\), while a pointwise excess bound uses \(N_{\rm lo}\) in its
final \(-N\) term. The root form \(K+\phi\) needs no lower \(N\) substitution.
\(U_{\rm old}\) is recomputed from stopped-low-two §4 (retained sources
plus its mixed-charge uniform bound), and is the audit's **gap-excluded**
bound. For pair-nine and capped-nine-peak the replayed gap is zero, so it bounds
the exact external \(S\). For nine-sign the table compares certificate
arithmetic with the exact recursive \(S\) only; it does not claim that
\(U_{\rm old}\) controls the uncomputed engine gaps. In contrast,
\(U_{\rm pw}\) and \(U_{\rm glob}\) are direct root bounds proved from (14),
so they apply to the true external \(S\) whenever the low-two hypotheses hold.
The table is therefore a slack comparison of the displayed certificates, not a
claim that all three columns use the same retained tree or gap convention.

| seller | \(S\) used | \(U_{\rm pw}\) | \(U_{\rm glob}\) | \(U_{\rm old}\) | \(U_{\rm old}-U_{\rm pw}\) | \(U_{\rm pw}/U_{\rm old}\) |
|---|---:|---:|---:|---:|---:|---:|
| pair-nine | 0.775973240112809 | 0.908627567931195 | 1.257359763481476 | 2.007981825048549 | 1.099354257117354 | 0.452507864661188 |
| capped-nine-peak | 0.0000903856800269154 | 0.000116390403454103 | 0.000116390403454103 | 0.000628754853466395 | 0.000512364450012291 | 0.185112532829656 |
| nine-sign | 0.0753976365110052 (recursive) | 0.0968712438823859 | 0.101342542846478 | 0.199736388798576 | 0.102865144916190 | 0.484995470605387 |

The piecewise construction improves the single affine root bound by
\(U_{\rm glob}-U_{\rm pw}\)=0.348732195550281 (pair), 0 (capped), and
0.00447129896409187 (nine-sign). The old-bound slack is positive on all three.
For nine-sign, the \(S\) column is only the exact recursive value; the audit's
small running-max residual is not silently included in an “actual” slack.

There are also two pointwise slack identities behind the construction:
\[
\big[L_{\max}+sN(1-b)\big]-\big[L_{\max}+sN(v-b)\big]=sN(1-v)\ge0,
\]
and
\[
\gamma(v-b)-G(v)\ge0.
\]
The first is the saving over the previous regime-free low-charge allowance;
the second is the global-secant slack removed by using exact affine \(G\) on
each piece. The propagated intercepts can still leave additional conservatism,
so no optimality of \(\phi_{\rm pw}\) is claimed.

The conditional \(C=K+1\) arithmetic is printed in `results.txt`. It is not
used for the unconditional table above, and no universal domination of the
previous score ceiling is claimed.

## 6. Reproduction and remaining open points

```sh
python3 -B unified-k/general-lab/plateau-excess/verify_plateau_excess.py
```

The script uses only the Python standard library and a read-only import of
`unified-k/breaker/canonical_k.py`. Proof assertions use exact `Fraction`
arithmetic and integer-square-root enclosures; displayed decimals are
diagnostics. Output is pinned in [results.txt](results.txt). No git operations
or delegated workers were used; only this directory was written.

`[OPEN]` Maximizer existence remains an inherited hypothesis for §9's selected
tree, although the supersolution proof in §4 does not need it. Uniform control
over every selection and any attaining-seller exclusion remain open. A canonical
engine replay with a positive **nonroot** plateau term also remains additional
coverage, not a hidden assumption in the algebra proved here.
