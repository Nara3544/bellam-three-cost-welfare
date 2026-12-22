# Uniform whole-prefix variation

## Verdict and quantified scope

This note develops a same-support variation on the **entire inactive prefix**, for an arbitrary inactive count \(\ell\ge1\) and an arbitrary live count. It does **not** prove full activation for \(9\le k\le109\).

The results are:

1. **An exact optimized transfer criterion (Theorem 1).** At an attaining adverse-tie seller, every nonnegative simultaneous transfer from inactive ranks to the zero atom gives a frozen-certificate derivative \(\mathcal D(\mathbf r)\le0\). The criterion is exact, count-independent, and uses no shorter-support odds gap. Since it is linear in the rates, optimizing over the whole prefix is equivalent to the \(\ell\) individual conditions \(\mathcal D_j\le0\); it does not create a new aggregate strict inequality.
2. **A no-predecessor-gap necessary chain (Theorem 2).** Proportional transfer over the whole prefix gives
   \[
   U_{\rm var}\le J_{\rm all}\le J_0/\kappa_0
   \le (N/\kappa_0)\,\eta(z-QcW).
   \]
   This is a rigorous necessary condition with no \(\bar K-K\) term. It is not an exclusion: no uniform domination of the right side by the left side is proved.
3. **A strict whole-block reentry gate (Theorem 3).** The existing whole-inactive-block reentry margin implies a strict, count-independent restriction on \(G/P\), \(\eta\), and \(G_1/G\). Optimizing its scalar step gives a slightly stronger coefficient. This is a necessary gate, not activation.
4. **An explicit collapse obstruction (Section 5).** At the higher odds \(K=26/5\), an exact nine-cost seller with two inactive and six live ranks has high score \(S>1\), while collapsing the inactive prefix gives \(S_{\rm coll}<1\). Split-prefix anchors verify the same phenomenon at support sizes \(9,10,11,12,15\); a finite-branch stability lemma with strict derivative and activity margins gives a **lemma-conditional** extension to every larger support size. This example is **outside** the cited cap-conditional odds range for \(9\le k\le109\); it is not a counterexample to activation there.

Throughout, Theorems 1–3 use the attaining canonical one-high normalization of `LIVE_BLOCK`, `INACTIVE_TRANSFER`, and `TERMINAL_GLOBAL`, with adverse least-acceptance ties. The explicit obstruction in Section 5 is a fixed-seller canonical-score comparison and makes no attaining claim.

## 1. Notation

Normalize the high buyer value to \(1\), the least seller cost to \(0\), and write
\[
0=c_0<c_1<\cdots<c_m<1,\qquad f_i>0,\qquad F_i=\sum_{r\le i}f_r,\qquad q=f_0.
\]
Let \(\ell\ge1\) be the last inactive positive high rank, so ranks \(1,\ldots,\ell\) are inactive and ranks \(\ell+1,\ldots,m\) are live. Put
\[
F=F_\ell,\quad Q=q/F,\quad \eta=1-Q,\quad C=1/F,\quad c=c_1,\quad b=c_\ell,
\]
\[
\mu=\sum_{i\le\ell}\frac{f_i c_i}{F},\qquad
\Delta(v)=\sum_{i\le\ell}\frac{f_i}{F}\min(v,c_i),\qquad
z=\sum_{i>\ell}\frac{f_i(1-c_i)}{F},\qquad d=M/F.
\]
The actual attained odds are \(K\), and \(h=d/(KQ)<c\). Write \(B=b-\mu\) and \(\kappa_0=Qb/B\).

Freeze a maximizing finite canonical tree. For a nonroot node \(v\), let \(w_v\) be its adjoint weight, \(n_v=n_K(v)\) its score, and \(n_{j,v}\) the selected child score on a retained rank-\(j\) edge (zero if that edge is discarded). The weights are unchanged if all gains and denominators are divided by \(F\). Let \(H\) be total nonroot weight and \(W\) the live-only nonroot weight used in `PREFIX_SCORE_LEAKAGE`.

## 2. Theorem 1: exact optimization over the whole inactive prefix

For rates \(r_j\ge0\) (\(1\le j\le\ell\)), perturb only the masses:
\[
f_0(\varepsilon)=q+\varepsilon\sum_{j\le\ell}r_j,\qquad
f_j(\varepsilon)=f_j-\varepsilon r_j\quad(j\le\ell),
\]
with every cost and every other mass fixed. For sufficiently small \(\varepsilon>0\), all atoms remain positive and the support size is unchanged.

At price \(p\), the CDF changes by
\[
\varepsilon\sum_{j:c_j>p}r_j.
\]
Thus a bid-profit multiplier is
\[
1+\varepsilon\frac{\sum_{j:c_j>p}r_j}{F(p)},
\]
whose numerator is nonincreasing and whose denominator is nondecreasing in \(p\). Consequently an old winning price or a smaller one wins after the perturbation, including adverse ties. Every retained old miss therefore remains feasible. Discarded edges can remain discarded in a lower certificate.

**Theorem 1 (optimized whole-prefix criterion).** In the attaining setting, the right derivative of the frozen lower certificate at \(\varepsilon=0\) is
\[
\boxed{\;
\mathcal D(\mathbf r)=
\sum_{v\ne\mathrm{root}}w_v\sum_{j=1}^{\ell}r_j
\left[c_j+(K-n_v)\min(v,c_j)-(v-c_j)_+n_{j,v}\right].
\;}\tag{1}
\]
The root contribution vanishes: live root gains are unchanged, and every inactive root edge has zero score. Since the frozen certificate touches the attaining high score at \(\varepsilon=0\) and is bounded above by \(1\) for small positive \(\varepsilon\),
\[
\boxed{\;\mathcal D(\mathbf r)\le0\quad\text{for every }\mathbf r\ge0.\;}\tag{2}
\]
Equivalently, with \(\mathcal D_j\) denoting the coefficient of \(r_j\) in (1),
\[
\boxed{\;\max_{1\le j\le\ell}\mathcal D_j\le0.\;}\tag{3}
\]
A positive \(\mathcal D_j\) would strictly improve the frozen certificate and hence exclude the candidate. No count of inactive or live ranks enters (1)–(3), and no predecessor odds gap appears.

**Proof.** For one unit of mass transferred from rank \(j\) to zero,
\[
E'(v)=\min(v,c_j),\qquad M'=-c_j,\qquad
g_j'(v)=-(v-c_j)_+.
\]
The nonroot raw equation is
\[
E(v)n_v=KE(v)-M+\sum_i g_i(v)n_{i,v}.
\]
Differentiating it with the selected arguments fixed and unfolding with the adjoint weights gives the displayed local source. The root source is proportional to \(n_K(\theta_j(1))\), which is zero for every inactive \(j\). Simultaneous feasibility was proved above, and linearity in the rates gives (1). Finally, (2) for all nonnegative rate vectors is equivalent to (3), by taking basis vectors and then arbitrary nonnegative combinations. \(\square\)

### Why whole-prefix rate optimization adds no aggregate strength

Equation (1) is linear in \(\mathbf r\). If all \(\mathcal D_j\le0\), then every simultaneous \(\mathcal D(\mathbf r)\le0\); if some \(\mathcal D_j>0\), that single rank already gives an exclusion. Thus optimizing over the entire prefix cannot strengthen the individual necessary conditions or turn a zero derivative into a strict one. A second-order or reactivation argument is still required.

### Proportional transfer and the no-gap chain

Take \(r_j=f_j\) for \(j\le\ell\). Before dividing by \(F\), the local expression is
\[
\sum_{j\le\ell}f_jc_j+(K-n_v)\sum_{j\le\ell}f_j\min(v,c_j)
-\sum_{j\le\ell}f_j(v-c_j)_+n_{j,v}.
\]
After dividing the derivative by \(F\), define
\[
U_{\rm var}:=\sum_{v\ne\mathrm{root}}w_v
\left[\mu+(K-n_v)\Delta(v)\right],
\]
and let \(J_{\rm all}\) be the score on **all** retained inactive-prefix edges, including internal prefix edges. Then
\[
\mathcal D_{\rm prop}/F=U_{\rm var}-J_{\rm all}.
\]
The first term is the same local expression appearing in fixed-live collapse, but here it is summed over the full frozen tree. The inactive child-score term cannot be discarded.

**Theorem 2 (necessary chain without a predecessor gap).** At an attaining inactive profile,
\[
\boxed{\;
U_{\rm var}\le J_{\rm all}\le\frac{J_0}{\kappa_0}
\le\frac{N}{\kappa_0}\,\eta(z-QcW),
\;}\tag{4}
\]
where \(J_0\) is the first-transition score, \(N\ge n(b)\) is any valid score ceiling, and the last step uses \(Z\le\eta(z-QcW)\) from `PREFIX_SCORE_LEAKAGE`.

**Proof.** The first inequality is Theorem 1 with proportional rates. The second is the generation-attenuation bound \(J_{\rm all}\le J_0/\kappa_0\) proved in `PREFIX_SCORE_LEAKAGE` §6. The third is \(J_0\le NZ\) followed by the stated gain bound. All normalizations are the common \(F\)-normalization defined above. \(\square\)

This chain contains no \(\bar K\) and no shorter-support comparison. It also does not prove \(U_{\rm var}>0\) uniformly, and even a positive \(U_{\rm var}\) need not dominate the right side. In particular, multiplying the inactive masses by a small factor scales the principal credit and leakage terms together. The chain is therefore a necessary gate, not an activation proof.

## 3. Theorem 3: a strict whole-block reentry gate

Use the whole-block notation of `UNIFORM_REENTRY`:
\[
P=F_\ell(1-c_\ell),\qquad
G=\sum_{i=1}^{\ell}f_i(1-c_i),\qquad
G_1=f_1(1-c_1),\qquad t=G_1/G.
\]
By the first-record-block structure in `LIVE_BLOCK`, \(P\) is the largest individual high-bid profit. Hence
\[
G\ge(F_\ell-q)(1-c_\ell)=\eta P.
\]
Also \(h<c_1\le c_\ell\) gives \(q(1-h)\ge QP\), so the strict reentry gap satisfies
\[
0<P-q(1-h)\le(1-Q)P=\eta P. \tag{5}
\]

The whole-block reentry theorem gives
\[
P-q(1-h)>G\,c_0(t),\qquad
c_0(t)=\min\!\left(\frac9{40},\frac{3t}{5}\right). \tag{6}
\]
Combining (5) and (6) yields the strict necessary gate
\[
\boxed{\;\frac{G}{P}<\frac{\eta}{c_0(t)}.\;}\tag{7}
\]
Equivalently, \(G c_0(t)\ge\eta P\) excludes an attaining inactive candidate. This condition is checkable for arbitrary \(\ell\), uses the entire inactive prefix, and requires no predecessor gap.

### Optimizing the scalar reentry step

Put \(Q_1=q/F_1\) and \(x_{\rm B}=(1-c_1)/Q_1\), so \(q x_{\rm B}=F_1(1-c_1)>0\) is the normalization of `INACTIVE_BYPASS`. Write \(g=G/(q x_{\rm B})\), \(u=G_1/(q x_{\rm B})\), and let \(m=(P-q(1-h))/(q x_{\rm B})\). The root comparison in `UNIFORM_REENTRY`, together with its remainder bound \((R_0+e)B(e)/K<2/3\), gives for every \(0<e<\min(u,g)\)
\[
m>e-\frac{2e^2}{3(g-e)}. \tag{8}
\]
Put \(x=e/g\) (distinct from the fixed bypass scale \(x_{\rm B}\)). The unconstrained maximizer of
\[
\phi(x)=x-\frac{2x^2}{3(1-x)}
\]
is
\[
x_*=1-\sqrt{\frac25},
\]
and its value is
\[
c_*:=\phi(x_*)=\frac{7-10\sqrt{2/5}}3
 =0.225148\ldots>
 \frac9{40}.
\]
Since \(u/g=t\), the admissible normalized steps are \(0<x<\min(t,1)\), with the endpoint \(x=t\) available by continuity when \(t<1\). Thus the supremum of the lower bound in (8), after multiplication by \(q x_{\rm B}\), is \(G\,c_{\rm opt}(t)\), where
\[
c_{\rm opt}(t)=
\begin{cases}
 \phi(t)=t-\dfrac{2t^2}{3(1-t)},&0<t<x_*,\\[4pt]
 c_*,&t\ge x_*.
 \end{cases}
\]
At an interior maximizing step, (8) is strict. At an endpoint maximizer, approaching by interior steps gives the weak inequality and gives a strict inequality for every slightly smaller coefficient. The optimized coefficient is strictly larger than \(c_0(t)\) for every \(t>0\). For \(t<x_*\), this follows from \(x_*<3/8\) and
\[
c_{\rm opt}(t)-\frac{3t}{5}
=\frac{2t(3-8t)}{15(1-t)}>0,
\]
and on \(t\ge x_*\) it follows from \(c_*>9/40\) and the definition of \(c_0\).

Without invoking any additional endpoint-strictness argument, the universal optimized necessary gate is therefore
\[
\boxed{\;Gc_{\rm opt}(t)\le\eta P.\;}\tag{7'}
\]
Thus \(Gc_{\rm opt}(t)>\eta P\) excludes an attaining inactive candidate. When \(t>x_*\), the maximizer is interior, so the necessary inequality is strict and equality also excludes. For \(0<t\le x_*\), the universal conclusion is the weak inequality above, together with \(Gc<\eta P\) for every \(c<c_{\rm opt}(t)\). Independently, the older strict gate (7) holds for every \(t\) and excludes \(Gc_0(t)\ge\eta P\), including equality.

Neither version gives a count-only exclusion: \(G/P\) can be arbitrarily close to \(\eta\) independently of \(\ell\), and \(t=G_1/G\) can be arbitrarily small. This is a precise obstruction to extracting a uniform activation theorem from the aggregate reentry margin alone.

## 4. Relation to the named collapse and transfer notes

- `FIXED_LIVE_COLLAPSE` uses a shorter unrestricted support comparison \(\bar K>K\) to obtain a positive gap term. Theorem 2 shows that a related necessary chain can be written without that term, but it does not supply the missing uniform contradiction.
- `MASS.md` derives conditional small-\(\eta\) floors from a shorter-support gap. Theorem 2 does not improve those floors into count exclusions and does not rely on their numerical constants.
- `pair-nine` and `transfer` document failed predecessor-certificate and sign tests at nine costs. Theorem 1 is a different, same-support variation; it does not assume a predecessor cube and does not repair those failed tests.
- The no-gap chain must not be read as \(J_0\ge U_{\rm var}\). The correct first inequality is \(U_{\rm var}\le J_{\rm all}\), followed by attenuation \(J_{\rm all}\le J_0/\kappa_0\). Dropping internal prefix edges would reverse the logical content of the argument.

## 5. Explicit obstruction to same-odds collapse

The following exact seller is specified in hazard/profit coordinates \(c_i=1-P_iY_i\), with \(P_i=\prod_{j\le i}(1-a_j)\):
\[
\begin{aligned}
(a_1,\ldots,a_8)=\,&(1/25,\ 13/250,\ 29/500,\ 17/250,\
 69/1000,\ 7/100,\ 37/500,\ 83/1000),\\
(Y_1,\ldots,Y_8)=\,&(231/250,\ 193/200,\ 23/25,\ 929/1000,\
 93/100,\ 181/200,\ 231/250,\ 93/100).
\end{aligned}
\]
At \(K=26/5\), exact rational canonical evaluation gives:

- exactly two inactive positive ranks followed by six live ranks;
- original high score \(S=1.0014801355075666\ldots>1\);
- after moving the first two positive atoms to zero, \(S_{\rm coll}=0.997092724726966\ldots<1\).

Both score intervals have zero width in the replay. Their exact rational SHA-256 identifiers (hash of `numerator/denominator`) are respectively
\[
\texttt{52215b9101779811d2a1b8d99f30d529346dab95a89a67ff979df7c2609443a6}
\]
and
\[
\texttt{4baeb903e87e00e24722a00272d79d8c548d3881a47ce11a46cb0794ce022b94}.
\]
Thus same-odds collapse need not preserve a high-score violation. A proof based only on “the original score is above one, so the collapsed score is also above one” is false without an additional comparison ingredient such as a strictly larger shorter-support odds level.

### Arbitrary inactive count by splitting

For \(\ell\ge2\), replace the first inactive atom \((c_1,f_1)\) by \(\ell-1\) atoms at
\[
c_{1,j}=c_1+\frac{2j-\ell}{2(\ell-1)}\delta,
\qquad j=1,\ldots,\ell-1,
\]
each with mass \(f_1/(\ell-1)\), leaving the second inactive atom and all six live atoms unchanged. For \(\ell=2\), make no change. The collapsed seller is independent of \(\delta\) and is exactly the collapsed seller above.

**Finite-branch stability lemma for this split path.** Suppose the base seller has (i) a strictly positive raw-branch derivative margin on every constant-\((m_i,r_i)\) segment tested by the canonical monotonicity certificate, (ii) strict root activity margins—every inactive threshold is strictly below \(v_{\rm act}=d/K\), and every live root term has a strictly positive lower bound—and (iii) preserved cumulative masses, profit ties, and branch data outside the split group, with new split branches converging to the corresponding base branches as \(\delta\downarrow0\). Then, for all sufficiently small \(\delta>0\), the split seller retains the base activity pattern and all strict canonical-score inequalities.

Indeed, there are finitely many affine profit crossings. Away from them the branch indices are fixed; the strict derivative margins prevent a new interior maximizer, and the strict activity and score gaps have positive minima. Choosing \(\delta\) below the finitely many corresponding continuity bounds prevents an activity crossing or sign change. Preserved outside-group ties prevent an adverse-tie switch at an unchanged price. This is a finite-branch stability argument, not an appeal to positive denominators alone or to a numerical limit.

The base seller satisfies (i)–(ii): the checker certifies eight strict raw-branch margins with minimum diagnostic \(0.19610803588636783\ldots\), and fourteen strict root activity margins with minimum diagnostic \(0.008376901417988709\ldots\). The construction satisfies (iii), and the collapsed seller is independent of \(\delta\). Since the base has \(S>1\) and \(S_{\rm coll}<1\), **if the stability lemma is accepted**, it gives an obstruction for every \(\ell\ge2\), hence at every support size \(k=\ell+7\ge9\), including \(k=109\) (\(\ell=102\)). The value of \(\delta\) is not made uniform or effective in \(\ell\).

The checker verifies the construction exactly at \(\delta=1/1000\) for \(\ell=2,3,4,5,8\), corresponding to \(k=9,10,11,12,15\), and rechecks both margin families at each anchor. These five anchors are the unconditional exact computational claims. The arbitrary-\(\ell\) statement is conditional on the analytical stability lemma above; it is not a claim that every \(\ell\) was computationally replayed or that the script proves the general lemma.

### Negative control at the target odds cap

Under the cited pinned nine-cost feasible-witness data and the inherited strict decrease of \(\gamma_k\) (`drop` and `drop-nine`; neither premise is reproved here), for \(9\le k\le109\),
\[
K_k<\frac{448146}{100000}=4.48146.
\]
The obstruction above uses \(K=26/5=5.2\), strictly outside that cap-conditional range. At the exact cap \(K=448146/100000\), the same original and collapsed sellers have respective scores
\[
0.8274426239960747\ldots<1,\qquad
0.8298876853866975\ldots<1,
\]
again with zero-width exact intervals. Accordingly, this example is evidence about the **method** of same-odds collapse, not a counterexample to activation or attainment for \(9\le k\le109\).

## 6. Exact checks and reproduction

From this directory, run:
\[
\texttt{python3 -B verify_uniform_variation.py}
\]
without \(-O\). The script uses only the Python standard library and a read-only import of `unified-k/breaker/canonical_k.py`.

It checks:

1. **500 exact dual-number finite-tree identities** for (1), including root terms, arbitrary rate vectors, and linearity in the rates. Synthetic trees are algebra regressions, not claimed physical extremizers.
2. **Proportional-prefix identities** for arbitrary split points \(\ell\), including the internal-prefix child-score term and the root term (which vanishes at a genuinely inactive root).
3. **Exact reentry algebra**: the old \(9/40\) step, the quadratic-surd optimizer \(x_*\), \(c_*\), its improvement over \(c_0\) on exact rational test points, and the gain-ratio rearrangement.
4. **Exact canonical obstructions** at \(K=26/5\) for \(\ell=2,3,4,5,8\): activity count, strict root activity margins, strict raw-branch derivative margins, mass/root-threshold/collapsed-seller invariants, support size, zero-width score intervals, \(S>1\), \(S_{\rm coll}<1\), and invariance of the collapsed score under splitting.
5. **The exact negative control** at the cited cap \(K=448146/100000\), plus the arithmetic witness-cap inequality and the fact that \(26/5\) lies above that cap. The feasible-witness and inherited-strict-decrease premises for the cap are cited, not reproved.

The script does not prove the upstream attaining framework, the generation-attenuation theorem, the reentry remainder bound, the general finite-branch stability lemma, the cap premises, or a uniform domain cover. Those are cited hypotheses or analytical arguments, not results inferred from the finite regressions. No git operations or delegated workers are used.
