# Mean-tangent tie inequalities on physical profiles

**Scope.** This note continues the signed mean-preserving tangent analysis of
[`mean-tangent`](../mean-tangent/README.md) using the tie-inequality addendum
at the foot of that README. It focuses on **exactly two inactive positive
ranks at \(k=9\)** with the cap \(K\le T_1=448146/100000=4.48146\), and on the
physical profiles from [`pair-nine`](../pair-nine/README.md) and
[`mean-tangent`](../mean-tangent/README.md). For each literal retained miss it
distinguishes **preserving the same winner** from **preserving *some* adverse
winner below the missed price**, reporting the maximum signed increment among
tied bids below the missed price vs among all tied bids. At ties and limiting
endpoints it derives necessary one-sided derivative signs where one orientation
is admissible, and gives an explicit reachable counterexample where **both**
orientations are blocked. All algebra is verified exactly in
[verify_mean_tangent_ties.py](verify_mean_tangent_ties.py); the canonical
engine `unified-k/breaker/canonical_k.py` is imported read-only.

Status labels: `[EXACT]` = proved and verified in exact rational arithmetic in
the verifier; `[CONDITIONAL]` = necessary only under the stated admissibility
hypothesis; `[OBSTRUCTION]` = exact counterexample to a method; `[OPEN]` = not
settled here. No git operations and no delegated workers were used; only this
directory was written.

**Attainment honesty.** All results are `[EXACT]` on the **sampled physical
profiles** P1–P4 below. None of P1–P4 is claimed to be an attaining
(minimizing) profile. The one-sided derivative signs are `[CONDITIONAL]` on
attainment and on the stated side's admissibility; they are not asserted at
any attaining profile.

## 1. Setup and the addendum's tie inequalities

Normalize the high buyer value to \(1\), the least seller cost to \(0\), and
write \(0=c_0<c_1<\cdots<c_m<1\), \(f_i>0\), \(F_i=\sum_{r\le i}f_r\). With
exactly two inactive positive ranks (\(\ell=2\)), the variant-A
mean-preserving tangent is one-dimensional. The addendum's generator in mass
units on costs \((0,c,b)\) (here \(c=c_1\), \(b=c_2\)) is
\[
\mathbf r_{\rm add}=(b-c,\,-b,\,c,\,0,\ldots),
\]
with CDF increments \(\delta F(0)=b-c>0\), \(\delta F(c)=-c<0\),
\(\delta F(b)=0\), and \(\delta F(p)=0\) for all \(p\ge b\). The verifier uses
the negated form \(\mathbf r=(c_1-c_2,\,c_2,\,-c_1,\,0,\ldots)\) (matching
`mean-tangent` §7), so **our \(+\mathbf r\) is the addendum's *negative*
orientation** and **our \(-\mathbf r\) is the addendum's *positive*
orientation**.

At a node with buyer value \(v\), let \(p^\*\) be the original least-acceptance
winning bid (adverse tie rule: among profit maximizers, the smallest price).
For each originally tied bid \(p\), the addendum imposes the linear inequality
\[
(v-p^\*)\,\delta F(p^\*)-(v-p)\,\delta F(p)\;\ge\;0,
\]
a sufficient one-sided condition for keeping \(p^\*\) optimal. We call the
left side the **signed increment** of challenger \(p\). A negative signed
increment means \(p\) overtakes \(p^\*\) to first order.

For each **literal retained miss** — a rank \(i\) with \(c_i>p^\*\) at a node
\(v\) — we distinguish:

- **Preserving the winner**: every signed increment is \(\ge0\); \(p^\*\)
  remains optimal.
- **Preserving *some* adverse winner below the missed price**: even if
  \(p^\*\) is overtaken, the new optimal price is still \(<c_i\), so the miss
  of rank \(i\) survives. This is strictly weaker than winner preservation.

We report \(\max\) and \(\min\) signed increment **among tied bids below
\(c_i\)** vs **among all tied bids**. If the most negative increment comes
from a challenger below \(c_i\), the miss survives; if it comes from a
challenger at or above \(c_i\), the miss is killed.

## 2. Profile P1: pair-nine \(k=9\) at \(K=T_1\) — root-level optimal-price tie

The exact \(k=9\) seller from `pair-nine` (two inactive ranks 1,2; six live
ranks 3–8; \(K=T_1=448146/100000\)) has a **root-level optimal-price tie**:
\[
(1-c_0)F_0=(1-c_2)F_2=\frac{2278125}{4194304},
\]
with all other root profits strictly smaller. The adverse winner is rank 0
(\(c_0=0\), least acceptance). There are **no internal tie points** in the
canonical range \((0,c_8]\): all seven exact crossing points lie above
\(c_8\) (`[EXACT]`).

Tangent rates: \(\mathbf r=(-1/10,\,1/5,\,-1/10,\,0,\ldots)\), with
\(\delta F(0)=-1/10\), \(\delta F(c_1)=1/10\), \(\delta F(c_2)=0\).

**Root tie signed increment** (challenger rank 2 vs winner rank 0):
\[
(1-0)\,\delta F(0)-(1-c_2)\,\delta F(c_2)=1\cdot(-\tfrac1{10})-\tfrac45\cdot0
=-\tfrac1{10}<0\quad(+\mathbf r),
\]
\[
+\tfrac1{10}>0\quad(-\mathbf r).
\]

**Orientation \(+\mathbf r\) (addendum's negative) — `[OBSTRUCTION]`:**
rank 2 overtakes rank 0; the new winning price is \(c_2=1/5\).

| Missed rank | \(c_i\) | Challenger \(c_2\) below \(c_i\)? | \(\max\) below | \(\max\) all | Winner preserved | Miss survives |
|---|---|---|---|---|---|---|
| 1 | \(1/10\) | no (above) | — | \(-1/10\) | no | **killed** (\(1/5>1/10\)) |
| 2 | \(1/5\) | no (equal) | — | \(-1/10\) | no | **killed** (\(1/5=c_2\)) |
| 3–8 | \(>1/5\) | yes | \(-1/10\) | \(-1/10\) | no | survives (\(1/5<c_i\)) |

The misses of the **inactive ranks 1,2 are killed**: the root reserve moves
from \(0\) to \(c_2\), so ranks 1,2 would trade at \(v=1\). The frozen
certificate's structure is invalid on this side.

**Orientation \(-\mathbf r\) (addendum's positive) — `[CONDITIONAL]`:**
rank 0 remains the winner; every root miss is preserved. Since there are no
internal ties, the full frozen tree structure is preserved on this side, and
the one-sided frozen derivative is admissible. At an attaining profile this
would force \(d\widehat S/d\varepsilon\le0\) along \(-\mathbf r\).

**Engine check** (`[EXACT]` on the sample): the exact zero-width score is
\(S(0)=0.7759732401\ldots\) (matching `pair-nine`). The one-sided finite
differences converge to a common value \(\approx0.03736\) from both sides
(\(\delta=10^{-4},10^{-5}\)). The root tie break under \(+\mathbf r\) changes
the \(r_i\) qualifier selections for ranks 1,2 (both lose their \(r=0\)
qualifier) but does **not** change the first-order score, because ranks 1,2
already contribute zero score (\(\theta_1(1)=\theta_2(1)=0\)). The obstruction
is **structural** (the frozen tree's selection record is wrong on the
\(+\mathbf r\) side), not a first-order score divergence — the certificate
validity argument (frozen \(\le\) true) is what breaks, not the derivative
value.

## 3. Profile P2: mean-tangent treatment \(k=4\) — internal qualifier tie

The treatment seller from `mean-tangent` §7 (\(q=1/3\), \(F_1=3/8\),
\(F_2=7/15\), \(c_1=2/5\), \(c_2=9/20\), \(c_3=692/825\), \(K=5\)) has an
exact **internal qualifier tie** at \(u^\*=36/55\):
\[
(u^\*-c_1)F_1=(u^\*-c_2)F_2=\frac{21}{220},
\]
with \(\theta_2(u^\*)=c_1\) exactly — a **cost-boundary kink** of \(n_K\)
(`[EXACT]`). The tie is *not* at the optimal reserve price at \(u^\*\) (rank 0
achieves \(12/55>21/220\)); it affects the \(r_2\) qualifier selection in the
\(\theta\) computation.

The qualifier condition is: \(r_2=\) largest \(r\in\{0,1\}\) with
\((u^\*-c_r)F_r\ge B_2(u^\*)\). At \(\varepsilon=0\), \((u^\*-c_1)F_1=B_2\)
(equality), so \(r_2=1\) and \(\theta_2(u^\*)=u^\*-B_2/F_1=c_1\).

Tangent rates: \(\mathbf r=(-1/20,\,9/20,\,-2/5,\,0)\), with
\(\delta F(0)=-1/20\), \(\delta F(c_1)=2/5\), \(\delta F(c_2)=0\).

**Qualifier tie break** (`[EXACT]`):
\[
\delta\big[(u^\*-c_1)F_1-(u^\*-c_2)F_2\big]
=(u^\*-c_1)\,\delta F(c_1)-(u^\*-c_2)\,\delta F(c_2)
=\frac{14}{55}\cdot\frac25-\frac{9}{44}\cdot0
=\frac{28}{275}.
\]

- **\(+\mathbf r\)**: \(+28/275>0\). \((u^\*-c_1)F_1>B_2\); \(r_2\) stays at
  1; \(\theta_2\) moves off \(c_1\) smoothly. `[CONDITIONAL]` the one-sided
  frozen derivative may be valid on this side.
- **\(-\mathbf r\)**: \(-28/275<0\). \((u^\*-c_1)F_1<B_2\); \(r_2\) drops to
  0; \(\theta_2(u^\*)\) jumps down from \(c_1\). `[OBSTRUCTION]` the tied
  qualifier drops and the frozen certificate is invalid — exactly the
  mechanism of `mean-tangent` §7.

**Profile P3 (control):** the same costs with masses nudged by \(1/1000\)
break the tie ((u^\*-c_1)F_1=658/6875\ne21/220=(u^\*-c_2)F_2\)).
`[EXACT]` No tie points remain; the frozen derivative is valid on both sides,
matching the `mean-tangent` control.

## 4. Profile P4: constructed both-orientations-blocked counterexample

We construct an explicit reachable \(k=4\) seller where **each tangent
orientation breaks a different tie**, so **both orientations are blocked**:
\[
c=\big(0,\ \tfrac14,\ \tfrac12,\ \tfrac{23}{24}\big),\qquad
f=\big(\tfrac13,\ \tfrac1{12},\ \tfrac14,\ \tfrac13\big),\qquad K=2.
\]

**Tie 1 — root optimal-price tie** (`[EXACT]`):
\((1-c_0)F_0=(1-c_2)F_2=1/3\). Adverse winner: rank 0.

**Tie 2 — internal qualifier tie** (`[EXACT]`): at \(u=11/12\),
\((u-c_1)F_1=(u-c_2)F_2=5/18\), with \(\theta_2(u)=c_1=1/4\) (cost-boundary
kink). The point \(u=11/12\) lies in segment \(j=3\) below
\(\theta_3(1)=15/16\), so it is on the canonical computation path.

Tangent rates: \(\mathbf r=(-1/4,\,1/2,\,-1/4,\,0)\), with
\(\delta F(0)=-1/4\), \(\delta F(c_1)=1/4\), \(\delta F(c_2)=0\).

| Tie | \(+\mathbf r\) signed increment | \(-\mathbf r\) signed increment |
|---|---|---|
| Root (rank 0 vs rank 2) | \(-1/4<0\): **breaks** (rank 2 overtakes) | \(+1/4>0\): preserves |
| Qualifier (rank 1 vs rank 2 at \(u=11/12\)) | \(+1/6>0\): preserves (\(r_2\) stays at 1) | \(-1/6<0\): **breaks** (\(r_2\) drops to 0) |

`[OBSTRUCTION]` **Both orientations are blocked.** Under \(+\mathbf r\) the
root optimal-price tie breaks, moving the root reserve from \(0\) to \(c_2\)
and activating the inactive ranks 1,2. Under \(-\mathbf r\) the internal
qualifier tie breaks, \(r_2\) drops from 1 to 0, and \(\theta_2(11/12)\) jumps
off the cost boundary \(c_1\). **No first-order necessary condition from the
frozen derivative is available on either side** at this profile. This is an
explicit reachable counterexample to any method that applies the frozen
signed-tangent derivative at ties without side-by-side admissibility checks.

**Why both-blocked requires two ties.** For a single tie, the signed
increments under \(+\mathbf r\) and \(-\mathbf r\) are negatives of each
other, so exactly one orientation preserves it. Both orientations can be
blocked only when the frozen tree contains **two ties with conflicting signed
increments** — here a root optimal-price tie (broken by \(+\mathbf r\)) and an
internal qualifier tie (broken by \(-\mathbf r\)).

## 5. Classification of sufficient rows using the two earliest costs

The addendum's classification is confirmed exactly on the physical profiles.
For the generator on costs \((0,c_1,c_2)\) with
\(\delta F(0)=c_1-c_2\), \(\delta F(c_1)=c_1\), \(\delta F(c_2)=0\) (our
\(+\mathbf r\); negate for the addendum's positive orientation):

- **Tie \((p^\*=0,\ p=c_2)\)** at value \(v\): signed increment
  \(v(c_1-c_2)<0\) always. Our \(+\mathbf r\) always breaks it; \(-\mathbf r\)
  always preserves it. (P1 root, P4 root.)
- **Tie \((p^\*=c_1,\ p=c_2)\)** at value \(v>c_1\): signed increment
  \((v-c_1)c_1>0\) always. Our \(+\mathbf r\) always preserves it;
  \(-\mathbf r\) always breaks it.
- **Tie \((p^\*=0,\ p=c_1)\)** at value \(v\): signed increment
  \(c_1^2-vc_2\), negative iff \(v>c_1^2/c_2\). The breaking orientation
  depends on \(v\).

**Miss-survival refinement.** If all tied challengers still miss the retained
rank (their prices are below \(c_{\rm miss}\)), their change of winner need
not impose a constraint — the miss survives regardless. This is visible in P1:
under \(+\mathbf r\) the misses of live ranks 3–8 survive (new winner
\(c_2=1/5\) is below their costs) even though the winner changes, while the
misses of inactive ranks 1,2 are killed (\(c_2\ge c_1,c_2\)). The
"maximum signed increment among tied below vs among all" distinguishes these
cases exactly: for ranks 3–8 the challenger is *below* the missed price
(\(\max_{\rm below}=\max_{\rm all}=-1/10\)); for ranks 1,2 it is *above*
(\(\max_{\rm below}\) undefined, \(\max_{\rm all}=-1/10\)).

## 6. Frozen live-only tree derivative invariant

**Question.** Can the frozen derivative be computed from the **live-only**
subtree (ranks \(>\ell\)) even when the excluded inactive subtree
(ranks \(\le\ell\)) moves under perturbation?

From `mean-tangent` eq. (2), \(d\widehat S/d\varepsilon=\sum_{j\le\ell}r_jT_j\)
with \(T_j=\sum_{v\ne\mathrm{root}}w_v[(v-c_j)^+n_{j,v}-(K-n_v)\min(v,c_j)]\)
summed over **all** nonroot nodes, including inactive-subtree nodes. The
conjectured invariant is that inactive-subtree nodes carry zero adjoint weight
\(w_v\) (reached only through zero-score edges), so their contribution
vanishes and the live-only derivative equals the full derivative.

`[OPEN]` Not settled here. The P4 counterexample shows the precondition fails:
when the inactive subtree moves (root tie breaks under \(+\mathbf r\)), the
tree **structure** itself changes, so no frozen derivative — live-only or
full — is valid on that side. The invariant can only hold on sides where the
full frozen structure is preserved, in which case the full derivative is
already available. Whether the live-only computation equals the full one on
admissible sides (a consistency check rather than an admissibility extension)
remains open.

## 7. Status summary

| Profile | Tie type | \(+\mathbf r\) | \(-\mathbf r\) | Status |
|---|---|---|---|---|
| P1 (pair-nine \(k=9\), \(K=T_1\)) | Root optimal-price (rank 0 vs 2) | breaks; kills misses of ranks 1,2 | preserves all | `[EXACT]` sample; `[CONDITIONAL]` attaining |
| P2 (mean-tangent \(k=4\)) | Internal qualifier (rank 1 vs 2 at \(u^\*\)) | preserves (\(r_2\) stays) | breaks (\(r_2\) drops, \(\theta_2\) jumps) | `[EXACT]` sample; matches §7 |
| P3 (control \(k=4\)) | none | valid | valid | `[EXACT]` |
| P4 (constructed \(k=4\)) | root optimal-price **and** internal qualifier | breaks root | breaks qualifier | `[OBSTRUCTION]` both blocked |

**Attaining vs samples.** Every result above is `[EXACT]` on the sampled
physical profiles P1–P4. None of these sellers is claimed to be attaining.
The one-sided derivative signs are `[CONDITIONAL]`: they become necessary
conditions only at an attaining profile and only on the side whose
admissibility is verified. Whether the §5 stationarity conditions of
`mean-tangent` bite at any actual attaining two-inactive nine-cost profile
remains `[OPEN]`.

## 8. Reproduction

```sh
cd unified-k/general-lab/mean-tangent-ties
python3 -B verify_mean_tangent_ties.py
```

Run without `-O`. Uses only the Python standard library plus a read-only
import of `unified-k/breaker/canonical_k.py`. All proof assertions use exact
`Fraction` arithmetic; floats appear only in diagnostic printouts. The script
verifies: the P1 activity pattern, root tie, signed increments, per-miss
classification (winner vs miss survival, max below vs all), and engine
finite differences; the P2 internal qualifier tie, \(\theta_2(u^\*)=c_1\)
kink, and qualifier-break signs; the P3 tie-breaking control; and the P4
both-orientations-blocked counterexample with both ties verified exactly.

## Follow-up: all live-edge cutoffs are invariant under fixed prefix mass

Let b be the last inactive cost at an attaining seller as in LIVE_BLOCK.
That note gives ((1-b)F(b)≥(1-c_i)F(c_i)) for every live cost (c_i>b).
For any parent value (b<v≤1) and any live cost (c_i<v),

```
(v−b)F(b)−(v−c_i)F(c_i)
 = (1−b)F(b)−(1−c_i)F(c_i)+(1−v)(F(c_i)−F(b)) ≥ 0.
```

Thus at reserve b the buyer bids b and misses all higher costs, with
least-acceptance ties favoring b. A mass perturbation on costs at
most b that keeps F(b) fixed leaves the CDF at all prices at or above
b unchanged. Hence it preserves the decision at reserve b as well as
the entire optimal bid correspondence at every higher reserve. For
either seller the missed-reserve set for any live cost is an initial
interval containing b. The two intervals therefore have the same
upper endpoint. When v≤b there are no live gains to compare.

This proves invariance of the live-edge cutoffs even when a low
winner changes. It does not make a live-only derivative equal to the
full derivative. A positive-score live parent can send positive
score into the low subtree, and omitting it can lose equality at
the unperturbed point. In P4 the root tie changes the low misses but
leaves the live miss intact, so P4 only blocks preservation of the
complete listed misses. A stationarity obstruction after removing
all zero-score edges would require a separate demonstration.

Exact checks on both signs of the tangent, on P1 and P4 at all
nonzero cost levels and at v=i/256, reproduce the live cutoffs.

If the perturbation also preserves the prefix's first moment, the
entire **live-only optimized score** is invariant at fixed K. The
restriction to arguments v≥b loses no value in the pruned problem.
Every nonroot argument is selected under an invariant live-edge
cutoff at least b. An argument below b has no live children and
can be moved to b, where its pruned score
`max(0,K−M/E(v))` is weakly larger since E is nondecreasing.
After these replacements, live gains, denominators E(v), M and
admissible cutoffs are the same on both sides. This equality is for
the pruned problem. The full score can still vary via the low
subtree and its feedback, which is where a useful tangent bound
must act.
