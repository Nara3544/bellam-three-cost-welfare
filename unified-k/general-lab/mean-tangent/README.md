# Signed mean-preserving tangent variations on the inactive prefix

**Scope.** This note studies **signed** simultaneous probability variations of an
attaining adverse-tie seller that preserve the inactive prefix's **total mass
\(F\)** and **conditional mean \(\mu\)** exactly. It derives the exact
frozen-certificate derivative of the linearized canonical tree via its
KKT/dual (adjoint) structure, states the resulting stationarity conditions as
candidate necessary conditions, proves the exact reflection relation to the
positive-direction coefficients of `uniform-variation`, and gives an **exact
rational obstruction** showing that the derivative must not be used at cutoff
ties without side-by-side admissibility checks. All algebra is verified
exactly in [verify_mean_tangent.py](verify_mean_tangent.py); the canonical
example uses the read-only engine `unified-k/breaker/canonical_k.py`.

Status labels used below: `[EXACT]` = proved and verified in exact rational
arithmetic in the verifier; `[CONDITIONAL]` = necessary only under the stated
admissibility hypothesis; `[OBSTRUCTION]` = exact counterexample to a method;
`[OPEN]` = not settled here. No git operations and no delegated workers were
used; only this directory was written.

## 1. Setting and notation

Normalize the high buyer value to \(1\), the least seller cost to \(0\), and
write \(0=c_0<c_1<\cdots<c_m<1\), \(f_i>0\), \(F_i=\sum_{r\le i}f_r\),
\(q=f_0\). Let \(\ell\ge1\) be the last inactive positive high rank (ranks
\(1,\dots,\ell\) inactive, ranks \(\ell+1,\dots,m\) live), and put
\(F=F_\ell\), \(Q=q/F\), \(\mu=\sum_{i\le\ell}f_ic_i/F\). Freeze a maximizing
finite canonical tree at the actual odds \(K\): for a nonroot node \(v\), \(w_v\)
is its adjoint weight, \(n_v=n_K(v)\) its score, and \(n_{j,v}\) the selected
child score on a retained rank-\(j\) edge (zero if discarded). Write
\(H=\sum_{v\ne\mathrm{root}}w_v\) for the total nonroot weight. The nonroot raw
equation is \(E(v)n_v=KE(v)-M+\sum_i g_i(v)n_{i,v}\) with
\(E(v)=\sum_l f_l(v-c_l)^+\), \(M=\sum_l f_lc_l\), \(g_i(v)=f_i(v-c_i)^+\); the
high score is \(S=\sum_i g_i(1)n_{i,\mathrm{root}}\). As proved in
`prover/PROJECTION_AND_VARIATION.md` §2 (Theorem 2 proof), the adjoint variables
of this linear system are **precisely the threshold-tree buyer weights
\(w_v\)** — this is the KKT/dual structure used throughout.

## 2. The signed mean-preserving tangent space

Perturb only the prefix masses, costs fixed:
\[
f_j(\varepsilon)=f_j+\varepsilon r_j \quad (0\le j\le \ell),\qquad
f_j(\varepsilon)=f_j \quad (j>\ell),
\]
subject to the two linear constraints
\[
\textstyle\sum_{j=0}^{\ell} r_j=0 \quad(\delta F=0),\qquad
\sum_{j=1}^{\ell} r_jc_j=0 \quad(\delta(F\mu)=0).
\]
Because the constraints are linear, \(F(\varepsilon)=F\) and \(\mu(\varepsilon)=\mu\)
hold **exactly** for every \(\varepsilon\) (until some mass hits \(0\)), not just
to first order: the variation preserves the low total mass and low conditional
mean of the prefix identically. Two variants:

- **Variant A (zero atom free).** \(r_0=-\sum_{j=1}^\ell r_j\) is determined by
  mass conservation; the only constraint on \(r_1,\dots,r_\ell\) is
  \(\sum_{j\ge1}r_jc_j=0\). Dimension \(\ell-1\); nontrivial iff \(\ell\ge2\).
- **Variant B (zero atom fixed).** \(r_0=0\) and both
  \(\sum_{j\ge1}r_j=0\), \(\sum_{j\ge1}r_jc_j=0\). Dimension \(\ell-2\);
  nontrivial iff \(\ell\ge3\).

**Rank dependence.** Both variants are vacuous at \(\ell=1\) (preserving \(F\)
and \(\mu\) with one positive inactive rank forces \(r\equiv0\)). Variant A is
one-dimensional at \(\ell=2\) — exactly the remaining open nine-cost case
(\(\ell=2\)) — where it yields a single scalar stationarity equation (§5).

## 3. Exact derivative under signed mass rates (KKT/dual of the linearized tree)

For **arbitrary signed** rates \(r_l\) on all ranks (rank \(0\) included),
define \(\delta E(v)=\sum_l r_l(v-c_l)^+\), \(\delta M=\sum_l r_lc_l\),
\(\delta g_l(v)=r_l(v-c_l)^+\). Differentiating the frozen raw equations with
the adjoint weights \(w_v\) frozen at \(\varepsilon=0\) (envelope theorem; the
\(dn_v/d\varepsilon\) terms cancel against the weight recursion
\(w_vg_i(v)=w_{\mathrm{child}}E(v_{\mathrm{child}})\)) gives
\[
\boxed{\;\frac{d\widehat S}{d\varepsilon}
=\underbrace{\sum_{i\in\mathrm{root\ edges}} r_i(1-c_i)^+n_{i,\mathrm{root}}}_{\text{root direct}}
+\sum_{v\ne\mathrm{root}} w_v\Big[(K-n_v)\,\delta E(v)-\delta M
+\sum_l \delta g_l(v)\,n_{l,v}\Big]\;}\tag{1}
\]
for the frozen-certificate value \(\widehat S(\varepsilon)\) (tree structure
fixed, all arithmetic recomputed under the perturbed masses).
`[EXACT]` Verified on 400 random synthetic trees with arbitrary signed rates
(including negative and rank-0 rates): the dual-number total derivative of the
recomputed frozen root score equals (1) identically, and (1) is linear in
\(\mathbf r\) (basis decomposition checked exactly).

## 4. Tangent specialization

On the tangent manifold of §2 (either variant),
\[
\delta M=0,\qquad
\delta E(v)=-\sum_{j=1}^{\ell} r_j\min(v,c_j),
\]
so \(E(v)\) is unchanged for \(v\ge c_\ell\) (both variants) and for
\(v\le c_1\) in variant B (in variant A it changes by \(r_0v\) there). Substituting
into (1):
\[
\boxed{\;\frac{d\widehat S}{d\varepsilon}
=\text{root direct}+\sum_{j=1}^{\ell} r_j\,T_j,\qquad
T_j=\sum_{v\ne\mathrm{root}} w_v\Big[(v-c_j)^+n_{j,v}-(K-n_v)\min(v,c_j)\Big]\;}\tag{2}
\]
`[EXACT]` Verified exactly on 583 random synthetic tangent configurations
(both variants): \(\delta M=0\), the \(\delta E\) formula at every node, and
(2) against the dual-number total derivative. At an inactive attaining profile
the root direct term vanishes (every inactive root edge has zero score, and
live ranks carry \(r_i=0\)), leaving \(d\widehat S/d\varepsilon=\sum_{j\le\ell}r_jT_j\).

**Reflection relation to the positive-direction methods.** Let
\[
D_j^{\mathrm{UV}}=\sum_{v\ne\mathrm{root}}w_v\Big[c_j+(K-n_v)\min(v,c_j)-(v-c_j)^+n_{j,v}\Big]
\]
be the per-unit bracket of `uniform-variation` Theorem 1 (mass moved from rank
\(j\) to the zero atom). Then
\[
\boxed{\;T_j=c_jH-D_j^{\mathrm{UV}}\;}\tag{3}
\]
`[EXACT]` (1762 exact checks). Hence the positive-direction necessary
conditions \(D_j^{\mathrm{UV}}\le0\) (\(j\le\ell\)) read \(T_j\ge c_jH\): the two
coefficient systems are reflections of each other through \(c_jH\).

## 5. KKT stationarity on the tangent space (candidate necessary conditions)

If the frozen certificate is a valid lower bound on the true score on **both**
sides (two-sided admissibility, §6), then at an attaining profile
\(d\widehat S/d\varepsilon\le0\) along \(r\) and along \(-r\), hence
\[
\sum_{j=1}^\ell r_jT_j=0\quad\text{for every tangent }r.
\]
`[CONDITIONAL]` This linear-algebra fact gives:

- **Variant A:** \(T_j=\beta c_j\) for one common \(\beta\) on all inactive
  ranks — equivalently, by (3), \(D_j^{\mathrm{UV}}=c_j(H-\beta)\): all
  positive-direction slacks are proportional to \(c_j\) with a single common
  factor. Combined with \(D_j^{\mathrm{UV}}\le0\): \(\beta\ge H\).
- **Variant B:** \(T_j=\alpha+\beta c_j\) (affine in \(c_j\)).
- **At \(\ell=2\) (variant A):** exactly one scalar equation
  \(T_1/c_1=T_2/c_2=\beta\ge H\).

`[EXACT]` The equivalences are verified exactly on 300 random instances
(basis directions \(r=c_je_i-c_ie_j\) for variant A; projected random
directions for variant B). **Rank-independence, honestly stated:** the
line/ray structure of the conditions is independent of \(\ell\), but the
*number* of independent scalar conditions equals the tangent dimension
(\(\ell-1\) / \(\ell-2\)); this is not a single count-free inequality. Unlike
`uniform-variation` Theorem 1 — where linearity in \(\mathbf r\ge0\) makes
whole-prefix optimization add nothing beyond the \(\ell\) individual
inequalities — the signed tangent converts inequalities into equalities, which
is genuinely new information per direction, but only under admissibility.

## 6. Admissibility at ties: when the derivative may be used

The necessary-condition logic needs \(\widehat S(\varepsilon)\le S_{\mathrm{true}}(\varepsilon)\)
on the side in question (frozen = lower bound). `uniform-variation` proves this
for positive transfers via profit-multiplier monotonicity (an old winning price
or a smaller one wins, so old misses remain misses). **Signed rates break that
monotonicity**: \(\delta F(p)=\sum_{l:c_l\le p}r_l\) can increase in \(p\), so
old misses can become trades. The exact selection structure is:

- **Qualifier sets only shrink away from \(\varepsilon=0\).** A strict
  non-qualifier (\(\pi_r<B_i\) strictly) stays out; a strict qualifier stays
  in; a tied qualifier (\(\pi_r=B_i\)) may drop. Hence \(r_i(\varepsilon)\le r_i(0)\)
  and thresholds \(\theta_i=v-B_i/F_{r_i}\) **jump only downward**; at a
  qualifier tie \(\theta_i=c_{r^*}\) exactly — a cost boundary, i.e. a kink
  point of \(n_K\).
- **Lemma (proof sketch).** \(\limsup_{\varepsilon\to0\pm}S(\varepsilon)\le S(0)\)
  at any tie: the sup in \(n_K\) masks value discontinuities (jumping regions
  have width \(O(\varepsilon)\)), and each \(\theta_i(1)\) either moves smoothly
  or jumps down. So the adverse score at a tie dominates both one-sided limits,
  and a jump side imposes **no** first-order necessary condition.
- **Checklist before using (1)–(2) on side \(\sigma\):** (i) every retained
  profit comparison strict at \(\varepsilon=0\), or tied comparisons break
  favorably on side \(\sigma\); (ii) no frozen argument sits exactly at a cost
  boundary unless the side-\(\sigma\) branch of \(n_K\) is the recorded one
  (at a qualifier tie the threshold sits exactly at \(c_{r^*}\), and the
  persistent side moves it into the *next* segment).
- **Structural lemma for the tangent (variants A/B).** Root-level (\(v=1\))
  qualifier ties among **live** ranks cannot be broken by the tangent: profits
  at ranks \(\ge\ell\) are frozen (\(\delta F_m=0\) for \(m\ge\ell\)), and a
  breakable tie at \(r^*<\ell\) would force every rank in \((r^*,i]\) to share
  the threshold \(c_{r^*}\), contradicting the inactive prefix. Breakable ties
  therefore live at inactive ranks (no direct score effect) or at internal
  nodes, where the sup masks value jumps but one-sided derivatives still
  acquire boundary terms.

## 7. Exact obstruction (verifier Part D)

**Treatment seller** (exact rationals): \(q=1/3\), \(F_1=3/8\), \(F_2=7/15\),
\(c_1=2/5\), \(c_2=9/20\), so \(u^*=\theta_3(1)=36/55\), \(c_3=692/825\),
\(K=5\). Ranks 1,2 are inactive (shared threshold \(23/100<v_{\mathrm{act}}\)),
rank 3 is live at \(u^*\), and the internal qualifier tie
\((u^*-c_1)F_1=(u^*-c_2)F_2=21/220\) holds exactly, with
\(\theta_2(u^*)=c_1\). The variant-A tangent at \(\ell=2\) is
\(r=(c_1-c_2,\,c_2,\,-c_1,\,0)\). A frozen-selection mirror (all selections
recorded at \(\varepsilon=0\), replayed under perturbation; dual arithmetic for
the derivative) reproduces the engine **exactly** at \(\varepsilon=0\):
\(S_0=208726820869/786062475000\).

**Control** (same costs, masses nudged by \(1/1000\) to break the tie): the
mirror equals the engine **exactly** at \(\pm\delta\) for
\(\delta\in\{10^{-4},10^{-5},10^{-6}\}\), and the one-sided finite differences
converge to the mirror derivative \(D(r)\) with \(O(\delta)\) error. The mirror
and derivative machinery are exact when no tie is present. `[EXACT]`

**Treatment results** `[OBSTRUCTION]` (all exact rationals in the verifier):
\[
D(r)=-\tfrac{13290404882713}{4669211101500000}<0,
\]
yet the exact one-sided derivatives are \(fd_+\approx-8.4\times10^{-5}\)
(first-order gap \(\approx2.76\times10^{-3}\), persisting as \(\delta\to0\))
and \(fd_-\approx+0.3759\) (gap \(\approx0.379\)). On the \(-\) side the frozen
certificate **overshoots** the true score with a sign flip:
\[
\widehat S(f-\delta r)>S_0>S_{\mathrm{true}}(f-\delta r)
\]
— the frozen score *rises* along \(-r\) while the true score *falls*. Since
\(D(-r)=-D(r)>0\), a UV-style exclusion rule applied to the feasible signed
direction \(-r\) would exclude this seller although the true score decreases
along \(-r\): a **false exclusion**. Mechanisms, both visible exactly: on the
\(+\) side the tied qualifier persists but \(\theta_2(u^*)\) crosses the cost
boundary \(c_1\) (kink of \(n_K\); the frozen record holds the wrong branch);
on the \(-\) side the tied qualifier drops (\(r_2:1\to0\)) and \(\theta_2(u^*)\)
jumps down.

**Scoping.** The seller is not claimed attaining (\(S_0\ne1\)); the example
obstructs the *method* of using frozen derivatives at ties without side-by-side
admissibility checks, not any activation or attainment claim — the same
scoping discipline as `uniform-variation` §5.

## 8. Comparison with BLOCK_TRANSFER and uniform-variation

- **BLOCK_TRANSFER** (`continuous/general-inactive-collapse`,
  `PREFIX_SCORE_LEAKAGE`): positive-direction-only block transfers of inactive
  mass to the zero atom, yielding scalar floors (e.g. \(q_0>69/200\)) through
  lower bounds on first-transition scores. Only right derivatives are
  available (\(r\ge0\) is feasible only for \(\varepsilon>0\)); the conclusions
  are inequalities.
- **uniform-variation** Theorem 1: same-support whole-prefix positive
  transfers; the exact optimized criterion \(\mathcal D(\mathbf r)\le0\) for
  \(\mathbf r\ge0\); linearity in \(\mathbf r\) means whole-prefix optimization
  adds nothing beyond the \(\ell\) individual conditions.
- **This note:** signed directions on the different manifold
  \(\{F,\mu\ \text{fixed}\}\). Both signs are feasible, so the first-order
  conditions become equalities (stationarity, §5) rather than inequalities —
  new information per direction — but only under two-sided admissibility (§6),
  which §7 shows can fail at ties. By (3) the two coefficient systems are
  exact reflections, so the tangent conditions can be checked from the same
  frozen tree as the positive-direction ones.

## 9. Status summary

| Statement | Status |
|---|---|
| General signed-rate derivative (1); linearity; dual identity on synthetic trees | `[EXACT]` (400 trees) |
| Tangent specialization (2): \(\delta M=0\), \(\delta E\) formula, \(D(r)=\) root \(+\sum r_jT_j\) | `[EXACT]` (583 configs) |
| Reflection \(T_j=c_jH-D_j^{\mathrm{UV}}\) | `[EXACT]` (1762 checks) |
| Stationarity equivalences (variant A: \(T\propto c\); variant B: affine) | `[EXACT]` algebra; `[CONDITIONAL]` as necessary conditions (need two-sided admissibility) |
| Qualifier sets only shrink; thresholds jump only down; \(\limsup S(\varepsilon)\le S(0)\) at ties | `[EXACT]` proof sketch §6 |
| Root live-rank qualifier ties unbreakable by the tangent (variants A/B) | `[EXACT]` proof sketch §6 |
| Exact tie obstruction: frozen derivative wrong at first order on both sides; overshoot + sign flip on the adverse side; false exclusion along \(-r\) | `[OBSTRUCTION]` (exact rationals, verifier Part D) |
| Mirror exactness on no-tie control (mirror == engine at \(\pm\delta\), \(fd\to D\)) | `[EXACT]` |
| Whether the §5 stationarity conditions bite at actual attaining profiles | `[OPEN]` |

## 10. Reproduction

```sh
cd unified-k/general-lab/mean-tangent
python3 -B verify_mean_tangent.py
```

Run without `-O`. Uses only the Python standard library plus a read-only
import of `unified-k/breaker/canonical_k.py`. The script checks: (A) 400
exact signed-rate dual-tree identities and rate linearity; (B) 583 exact
tangent specializations and 1762 reflection relations; (C) the stationarity
algebra on 300 random instances; (D) the exact treatment/control canonical
experiment of §7 with zero-width exact score intervals. Synthetic trees are
algebra regressions, not claimed physical extremizers; the canonical example
is an exact fixed-seller computation and makes no attaining claim.

## A finite dual condition with tied bids

Take a frozen tree whose retained miss constraints hold at the selected
reserves, including the adverse tie rule at each endpoint used. At
every such edge use the original least-acceptance winning bid (p_*).
For each originally tied bid (p), impose the linear inequality

```
(value − p*) δF(p*) − (value − p) δF(p) ≥ 0.
```

Here value is the edge's fixed parent value. This is a sufficient
one-sided condition for keeping (p_*) optimal. Profit is affine in
the mass perturbation, so originally strict comparisons stay strict
for sufficiently small positive steps. The retained equalities
preserve the order of acceptance probabilities because cost atoms
stay positive. Thus at a remaining tie the adverse choice still
favors the earliest price. At zero profit one may include abstention
as a bid of fixed zero payoff and zero acceptance. The condition
preserves an actual original miss. A limiting endpoint without a
literal miss requires a separate justification.

Write the displayed rows as (Ar≥0) and the mass and mean equalities
as (Br=0). On this cone the frozen derivative (D(r)=d^Tr) must
satisfy (D(r)≤0) at attainment. By the polar-cone form of Farkas's
lemma this is equivalent to the finite dual condition

```
d = Bᵀμ − Aᵀλ,     λ≥0.
```

In the absence of active tie rows it recovers the affine condition on
the derivative coefficients. For exactly two inactive positive ranks
with the zero mass free, the mean-preserving subspace is a line. Test
a generator in each orientation against the rows. Two feasible
orientations force a zero derivative, one orientation gives a sign
constraint, and opposing active rows can leave only the zero direction.
This only uses sufficient constraints. A tie may allow more directions
when maintaining the same winner is unnecessary for maintaining a miss.

For two positive low costs c<b an explicit generator in mass units is
((b-c,-b,c)) on costs (0,c,b). Its CDF increment is positive at
price zero, negative at c, and zero from b upward. For a positive
optimal profit, profit increments at tied prices have the same
ordering as their relative CDF increments. The positive orientation
preserves any tied least-cost winner at zero, and the negative
orientation preserves a tied least-cost winner at c. Ties with least
winner at b or above are unchanged. More precisely, the positive
orientation violates preservation only when a least winner at c
is tied with a later price, and the negative orientation violates
preservation only when a least winner at zero has a higher tied
price. This classifies the sufficient rows using the two earliest
costs. If all tied alternatives still miss the retained rank, their
change of winner need not impose a constraint.
