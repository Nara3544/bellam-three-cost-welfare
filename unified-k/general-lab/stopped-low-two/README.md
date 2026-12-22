# Stopped low-two: the actual retained-set high-test identity (challenge to aggregate-low-two §8)

**Scope.** This note independently challenges Section 8 of
[aggregate-low-two](../aggregate-low-two/README.md) (the correction to U5) and
derives the **actual external high-test identity** for the stopped tree: the
root plus all occurrences reached exclusively by live edges, stopping before
every inactive edge. It pins down all normalizations, the exact zero-score
retention rule, the boundary selections at or below \(b\), and the running-max
gap terms that Section 8's displayed identity omits. Everything is replayed
exactly in [verify_stopped_low_two.py](verify_stopped_low_two.py) against the
read-only canonical engine on the same three nine-cost sellers at
\(K=T_1=448146/100000\): pair-nine, capped-nine-peak, nine-sign.

Write \(q=f_0\), \(p=f_c\), \(s=f_b\), \(c=c_1\), \(b=c_2\), \(M\) the global
mean, \(d=M/q\), \(h=M/(qK)\), \(E(v)=\sum_l f_l(v-c_l)^+\),
\(g_j(v)=f_j(v-c_j)^+\), \(L_v=E(v)/q\). Ranks 1,2 are inactive, ranks 3–8
live; high contact at \(b\) and \(h<c\) are verified exactly on all three
sellers.

Status labels: `[EXACT]` = proved and checked in exact rational arithmetic;
`[BOUND]` = rigorous interval enclosure; `[FLOAT]` = float-engine diagnostic
only; `[OPEN]` = not settled here. **No displayed seller is claimed to be
attaining, minimizing, or a welfare counterexample.**

## 1. Conventions pinned (what Section 8 leaves implicit)

The frozen selected tree of TERMINAL_GLOBAL, in unnormalized coordinates:

- **Root**: value \(v=1\), weight \(w_{\text{root}}=1\), score
  \(n_{\text{root}}:=\psi(1)\) the **raw** source at 1. The root equation
  \(E(1)\psi(1)=KE(1)-M+S\) with \(S=\sum_{i\ge1}g_i(1)n_K(\theta_i(1))\) is an
  exact identity, not an assumption — but note \(v=1>c_8\) lies **outside the
  engine's envelope domain**, and a genuinely "selected" root (running max up
  to 1) would add an uncomputable root gap \(E(1)(n_K(1)-\psi(1))\). Section
  8's "the root equation is assumed selected" is really "root score := raw
  \(\psi(1)\)"; with it, \(L_{\text{root}}n_{\text{root}}=KL_1-d+S/q\), so the
  displayed identity is a rearrangement **for** \(S\), not an independent
  constraint. `[EXACT]`
- **Node equation** at a node with value \(v\) and score \(n_v\):
  \(E(v)n_v=KE(v)-M+\sum_{j\ge1}g_j(v)n_{\text{child}(j,v)}\). With
  \(n_v=n_K(v)\) (envelope value at the node) this carries the **running-max
  gap** \(\mathrm{GAP}(v)=E(v)(n_K(v)-\psi(v))\ge0\), zero iff \(v\) itself
  attains the running max. `[EXACT]`
- **Weight recursion**: \(w_{\text{child}}=w_{\text{parent}}\cdot g_{\text{edge}}/E(v_{\text{child}})\)
  with \(E\) evaluated at the **child node's own value**. Mixing conventions
  (e.g. \(E\) at the cutoff while the node sits at a selected argument) breaks
  the cancellation. `[EXACT]`
- **Zero-score children**: a child is omitted iff its score is 0, and the exact
  rule is **cutoff \(t\le h\)** (proved: \(n_K\) is nondecreasing,
  \(n_K=\max(0,K-M/(qt))\) exactly on \((0,c_1]\), and \(n_K(c_1)>0\) when
  \(h<c_1\); hence \(n_K(t)>0\iff t>h\)). Omitted children contribute exactly
  0; the weight recursion is undefined for them (\(E(0)=0\)) and must be
  excluded explicitly — Section 8 does this correctly. On all three sellers
  **zero** zero-score live edges occur at retained nodes. `[EXACT]`

Two node placements are possible, and Section 8 conflates them:

- **(A) Cutoff placement** (used in the verifier): node value = cutoff \(t\)
  (always rational), score \(n_K(t)\). All-rational and engine-computable, but
  carries gap terms \(\mathrm{GAP}(t)\ge0\).
- **(B) Selected-argument placement** (TERMINAL_GLOBAL's "fix a maximizing
  argument"): node at \(u^*=\arg\max_{u\le t}\psi(u)\), score
  \(\psi(u^*)=n_K(t)\). Gap-free, but \(u^*\) can be **irrational** (interior
  low-prefix peak — capped-nine-peak is the host) and can lie **below \(b\)**.

## 2. The actual identity

Let \(R\) be the retained set (root + live-edge-reachable occurrences,
zero-score children omitted). Summing the node equations over \(R\) with their
original weights, the live-retained edge terms cancel via
\(w_vg=w_{\text{child}}E(v_{\text{child}})\); live-discarded edges contribute
0; the inactive edge terms remain. The exact result (unnormalized):

\[
\boxed{\;S=\underbrace{K\!\!\sum_{v\in R\setminus\{\text{root}\}}\!\!w_vE(v)-M H_R}_{\text{retained sources}}
+\underbrace{\sum_{v\in R}w_v\,\hat I(v)}_{\text{stopped low terms}}
+\underbrace{\sum_{v\in R\setminus\{\text{root}\}}w_v\,\mathrm{GAP}(v)}_{\text{running-max gaps}}\;}
\]

with \(H_R=\sum_{R\setminus\{\text{root}\}}w_v\) and
\(\hat I(v)=\sum_{j\in\{1,2\}}g_j(v)n_K(\theta_j(v))\). Normalized (divide by
\(q\)): \(S/q=\sum w_v(KL_v-d)+\sum w_v\hat I(v)/q+\sum w_v\Gamma(v)\),
\(\Gamma=\mathrm{GAP}/q\). `[EXACT]`

**Stopped low terms, exactly.** For \(v>b\), \(\hat I(v)=L(v)\), the
aggregate-low-two §1 low charge — so Section 3's uniform mixed bound applies
to these parents with **any** weights. For \(v\le b\) (boundary selections),
\(\hat I(v)\ne L(v)\): for \(c<v\le b\) only the rank-1 edge exists,
\(\hat I(v)=p(v-c)n_K(\theta_1(v))\); for \(v\le c\), \(\hat I(v)=0\). Such
nodes have no live children (live costs \(>b\ge v\)), so they are leaves of
\(R\). Section 8's displayed \(\sum_R w_vL(v)/q\) is **invalid** at boundary
nodes; its prose caveat ("must be treated as a boundary term") concedes the
gap but the formula ignores it. `[EXACT]`

**Challenge summary vs Section 8.** The displayed identity
\(L_{\text{root}}n_{\text{root}}=\sum_Rw_v(KL_v-d)+\sum_Rw_vL(v)/q\) is
equivalent to \(S/q=\sum_{R\setminus\{\text{root}\}}w_v(KL_v-d)+\sum_Rw_vL(v)/q\),
which differs from the actual identity by (i) the **missing gap terms**
\(\sum w_v\Gamma(v)\ge0\) — zero only under placement (B) or when every
retained cutoff is itself a maximizing argument; (ii) the **missing boundary
split** at \(v\le b\); (iii) the unpinned root/weight normalizations of §1.
The U4 regime-boundary jump (aggregate-low-two §4) proves \(\psi\) can jump
**down** at \(v^*\), so plateau windows with positive gaps exist in general;
whether a retained cutoff lands in one is selection-dependent.

**Discarded-subtree telescoping** (Section 8's "equivalently" claim): summing
the node equations over a complete discarded positive subtree \(T\) below an
inactive edge telescopes to
\(w_{\text{child}}E(t)n_t=K\sum_Tw_uE(u)-M\sum_Tw_u+\sum_Tw_u\mathrm{GAP}(u)\)
— the incoming edge contribution equals the signed local sources **plus the
same gap terms**. Verified exactly on the deepest positive inactive subtree of
each seller (2 nodes on pair-nine; brackets exactly 0 there). `[EXACT]`

## 3. Engine tests on the three nine-cost sellers

The retained tree is built **exactly** (structure rule: live edge retained iff
gain \(>0\) and cutoff \(>h\); weights exact rationals). High contact forces
every live cutoff at a parent \(>b\) to satisfy \(r_i\ge2\) and
\(\theta_i(v)\ge b\) (asserted from `theta_at` at every retained node), so
under placement (A) **no boundary nodes can occur** (\(v=b\) only in tie
cases); all three sellers confirm \(v_{\min}>b\) strictly. `[EXACT]`

| seller | nodes (nonroot) | max depth | \(H_R\) | \(M_1=\sum w_vv\) | \(v_{\min}\) | zero-score live edges | boundary nodes |
|---|---|---|---|---|---|---|---|
| pair-nine | 33 (32) | 5 | 0.93727 | 0.31780 | 0.25 | 0 | 0 |
| capped-nine-peak | 64 (63) | 6 | 3.1108e-4 | 3.4563e-5 | 0.11081 | 0 | 0 |
| nine-sign | 64 (63) | 6 | 0.039138 | 0.025882 | 0.63348 | 0 | 0 |

**Flow identity (exact, gains only)**: summing \(E(v)=qv+\sum_{l\ge1}g_l(v)\)
over \(R\) with weights gives
\(q\sum_{v\in R}w_vv=E(1)-G_{\text{disc}}-G_{\text{inact}}\), hence
\(qM_1=G_{\text{ret}}-G_{\text{disc}}^{\text{deep}}-G_{\text{inact}}^{\text{deep}}\le qZ_{\text{live}}\).
Verified exactly on all three sellers. `[EXACT]`

**Identity tests.**

- **pair-nine** `[EXACT]`: all 32 retained nodes have zero-width engine
  \(n_K(v)=\psi(v)=n_{\text{rec}}(v)\) (every cutoff is a maximizing argument;
  gap sum exactly 0), and the engine score equals the stopped identity
  exactly: \(S=0.775973240112809=0.728828633660804+0.0471446064520048+0\).
- **capped-nine-peak** `[EXACT]`: same, all 63 nodes zero-width;
  \(S=9.03856800269154{\times}10^{-5}=8.72476665871142{\times}10^{-5}+3.13801343980116{\times}10^{-6}+0\).
  Note this seller hosts the nonmonotone low prefix (U3), yet no retained
  cutoff lands in the decreasing window.
- **nine-sign** `[EXACT]` + `[BOUND]`: the exact engine is **intractable in the
  live region** (above \(c_3\)): measured here, \(\theta=0.6739\) takes 14.2s
  at tol \(10^{-3}\) while \(\theta\ge0.684\) did not finish within 25 min at
  tol \(10^{-3}\)/30 splits (nor 240s at tol \(10^{-2}\)/5 splits) — the
  branch-and-bound recursion over the six-atom live suffix explodes. What is
  verified exactly: the tree, weights, flow identity, sources
  (\(0.0655527442029192\)) and stopped low terms (\(0.00984489230808594\),
  via the below-\(c\) closed form at the b-regime common cutoffs), and the
  **algebraic identity** \(S_{\text{rec}}=\text{sources}+\text{inactive}\)
  (\(S_{\text{rec}}=0.0753976365110052\), exact rational equality). Engine
  containment: at root cutoffs \(\theta\le0.6739\) the rigorous intervals
  satisfy \(\text{lo}\le n_{\text{rec}}\le\text{hi}\) with
  **\(\text{lo}=n_{\text{rec}}\) exactly** (widths \(8.8{\times}10^{-7}\) to
  \(10^{-3}\)); all 32 retained nodes below \(c_3\) are contained with max
  width \(7.5{\times}10^{-9}\). Residual:
  \(S_{\text{true}}-S_{\text{rec}}=\sum w_v\mathrm{GAP}(v)\in[0,\,6.0{\times}10^{-6}]\)
  rigorously on the attempted cutoffs; the two intractable cutoffs
  (\(\theta=0.684,0.694\), gains \(\approx2.5{\times}10^{-3}\)) are
  float-diagnostic only (float minus recursive \(\approx-5{\times}10^{-9}\)).
  `[BOUND]`/`[FLOAT]`

On all three sellers the float canonical engine cross-checks
\(S_{\text{float}}\) against sources+inactive to \(\le6.3{\times}10^{-10}\)
(consistent with gap sum \(\ge0\) up to float noise). `[FLOAT]`

**Verdict on Section 8.** Its identity is **exact on all three test sellers**
(gap sum exactly 0 on pair-nine and capped-nine-peak; bounded by
\(6{\times}10^{-6}\) on nine-sign) and its zero-score handling and
telescoping claim are correct. But as a *derivation* it is incomplete: the
gap terms, the boundary split, and the root/weight normalizations are missing
from the displayed formula, and each is live in general (U4 jump; placement-B
selected arguments below \(b\) at low-prefix interior peaks; \(v=1\) outside
the envelope domain).

## 4. Uniform retained-source + mixed-charge bound via live flow moments

Every retained nonroot value exceeds \(h\) (positive score), so
\(H_R<M_1/h\); convexity of \(E\) with \(E(0)=0\) gives \(E(v)\le vE(1)\), so
\(\sum w_vL_v\le L_1M_1\). With the flow identity \(M_1\le Z_{\text{live}}\)
and \(v_{\min}>b\) (high contact):

\[
\text{sources}\le(KE(1)-M)M_1\le\max(0,KE(1)-M)\,\tfrac{G_{\text{live}}^{\text{root}}}{q},
\qquad
H_R\le\tfrac{M_1}{v_{\min}}\le\tfrac{Z_{\text{live}}}{b},
\]
\[
\sum_{v\in R,\,v>b}w_vL(v)\;\le\;H_R\big(L_{1\max}+sN_b(1-b)+L_{\max}\big)
\;\le\;\tfrac{Z_{\text{live}}}{b}\big(L_{1\max}+sN_b(1-b)+L_{\max}\big),
\]

where \(L_{1\max}=(\sqrt{Kqc}-\sqrt M)^2\), \(L_{\max}=(\sqrt{KA}-\sqrt M)^2\)
are the aggregate-low-two §3 constants and \(N_b=n_K(b)\). All quantities are
seller constants except the selection-dependent \(M_1,v_{\min}\), which are
themselves bounded by \(Z_{\text{live}}\) and \(b\). Verified on all three
sellers (exact rationals + integer-sqrt enclosures):

| seller | sources actual | sources bound | stopped low actual | stopped low bound | total uniform | actual \(S\) | slack |
|---|---|---|---|---|---|---|---|
| pair-nine | 0.72883 | 1.27374 | 0.047145 | 0.73424 | 2.00798 | 0.77597 | 2.59× |
| capped-nine-peak | 8.7248e-5 | 2.6058e-4 | 3.1380e-6 | 3.6818e-4 | 6.2875e-4 | 9.0386e-5 | 6.96× |
| nine-sign | 0.065553 | 0.106313 | 0.0098449 | 0.093423 | 0.199736 | 0.075398 | 2.65× |

**Actual residual.** (i) The **gap terms** \(\sum w_v\mathrm{GAP}(v)\) are not
controlled by any flow moment — they vanish iff every retained cutoff attains
the running max (exactly true on pair-nine/capped-nine-peak; bounded by
\(6{\times}10^{-6}\) on nine-sign), and the U4 jump shows plateaus exist in
general. (ii) The **boundary terms** at \(v\le b\) are outside the §3 mixed
bound; absent under placement (A) + high contact, live under placement (B).
(iii) The **slack**: the uniform bound exceeds the actual stopped
contribution by 2.6–7.0× on the test sellers (the §3 constants
\(L_{1\max}+sN_b(1-b)+L_{\max}\) dominate), so even with zero gaps the joint
bound is too weak to exclude an attaining seller (\(S=1\)) — Section 8's
"remaining problem" is real and quantified here. Whether a sharper
selection-dependent bound (using \(M_1,v_{\min}\) instead of
\(Z_{\text{live}},b\)) closes the gap at an actual attaining profile remains
`[OPEN]`.

## 5. Reproduction

```sh
cd unified-k/general-lab/stopped-low-two
python3 -B verify_stopped_low_two.py
```

Run without `-O`. The script uses only the Python standard library plus a
read-only import of `unified-k/breaker/canonical_k.py` (exact `ExactCanonicalEnv`
and the float `FloatCanonicalEnv` for cross-checks). Proof assertions use
exact `Fraction` arithmetic and integer-square-root enclosures; floats appear
only in diagnostics and the labeled float cross-checks. Runtime is dominated
by the nine-sign engine containment (about 2–3 minutes; the intractable
live-region cutoffs are skipped with documented timing evidence). Output is
pinned in [results.txt](results.txt). No git operations or delegated workers
were used; only this directory was written.
