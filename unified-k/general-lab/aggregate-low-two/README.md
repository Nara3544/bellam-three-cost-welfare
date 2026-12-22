# Uniform aggregate bound for the two-inactive low charge over live parents

**Scope.** This note continues
[low-two-envelope](../low-two-envelope/README.md) and
[mean-tangent-ties](../mean-tangent-ties/README.md): exactly two inactive
positive costs \(c<b\), an arbitrary live suffix, adverse least-acceptance
ties, and the high-contact property of \(b\) from
[LIVE_BLOCK](../../wave3/teamB_localization/LIVE_BLOCK.md). It derives (i) the
exact per-parent regime split of the \(l=2\) low charge \(L(v)\) at every live
parent \(v\in(b,1]\), (ii) the exact Jensen deficit identity and a **uniform
aggregate bound over all live parents** for any weights, and (iii) the
unfolding analysis: what proves (denominator absorption, exactness below
\(c\), the regime-boundary jump) and what fails (the running-max gap on
\([c,b]\), the frozen-tree cancellation, the argmax selection). All algebra
and all displayed examples are replayed exactly in
[verify_aggregate_low_two.py](verify_aggregate_low_two.py) on three exact
nine-cost sellers at \(K=T_1=448146/100000\).

Write \(q=f_0\), \(p=f_c\), \(s=f_b\), \(F_1=q+p\), \(F=F(b)=q+p+s\),
\(W=pc+sb\), \(M\) the global seller mean, \(r=p/q\), \(h=M/(qK)\),
\[
H=F-q=p+s,\qquad A=bF-W=qb+p(b-c),\qquad
v_*=\frac{bF-cF_1}{s},\qquad D(v)=bF-Hv,\qquad
v_z=\frac{bF-M/K}{H}.
\]
The attaining-seller hypothesis \(h<c\) from INACTIVE_TRANSFER is assumed
where stated. Note \(A-qc=F_1(b-c)>0\) and \(qc>qh=M/K\), so
\(L_{\max}(A)>L_{\max}(qc)>0\) for \(L_{\max}(x)=(\sqrt{Kx}-\sqrt M)^2\).

Status labels: `[EXACT]` = proved and checked in exact rational arithmetic;
`[OBSTRUCTION]` = exact counterexample to a proposed shortcut; `[OPEN]` = not
settled here. **No displayed seller is claimed to be attaining, minimizing, or
a welfare counterexample.** The bound is on the low numerator \(L(v)\) only.

## 1. High contact fixes both low cutoffs at every live parent

For a parent \(b<v\le1\) and any live cost \(c_i<v\),
\[
A_b(v)-(v-c_i)F_i=\big[(1-b)F-(1-c_i)F_i\big]+(1-v)(F_i-F)\ge0,
\]
so the suffix maxima needed for the two low cutoffs are
\(B_c(v)=\max(A_c(v),A_b(v))\) and \(B_b(v)=A_b(v)\), where
\(A_c(v)=(v-c)F_1\), \(A_b(v)=(v-b)F\). The exact adverse-tie cutoffs are
(the low-two-envelope §2 table, re-verified against the engine at every test
parent):

| Regime | \(\theta_c(v)\) | \(\theta_b(v)\) |
|---|---|---|
| \(b<v\le v_*\) (\(A_c\ge A_b\)), "c-regime" | \(\max(0,c-r(v-c))\le c\) | \(v-A_b/F_1\in[c,b]\) |
| \(v>v_*\) (\(A_b>A_c\)), "b-regime" | \(\max(0,v-A_b/q)\) | same, common cutoff \(<c\) |

The low numerator at the parent is
\[
L(v)=p(v-c)\,n(\theta_c(v))+s(v-b)\,n(\theta_b(v)).
\]
The **direct inactive score contribution is exactly \(L(1)\)**: the root
terms \(f_1(1-c)n(\theta_1(1))+f_2(1-b)n(\theta_2(1))\) are the parent
\(v=1\) charge. On all three test sellers \(L(1)=0\) (ranks 1,2 inactive at
the root), matching the engine. `[EXACT]`

## 2. Exact charge in each regime, splitting zero and c carefully

**b-regime, positive branch.** The common cutoff is
\(\theta=\max(0,v-A_b/q)<c\) (strictly below \(c\) for \(v>v_*\)), and
\[
D=q\theta=bF-Hv\ \text{is affine in }v,\qquad
G=p(v-c)+s(v-b)=Hv-W=A-D>0
\]
(\(G>0\) at every parent \(v>b\) since \(W/H\in(c,b)\)). Because
\(\theta<c\), Section 4 (U2) gives \(n(\theta)=K-M/D\) **exactly**, so
\[
\boxed{\;L=(A-D)\Big(K-\frac MD\Big)=KA+M-KD-\frac{MA}{D},\qquad
\frac MK<D<A.\;}
\]
`[EXACT]` Strictly concave in \(D\) (\(L''=-2MA/D^3<0\)).

**b-regime, zero branch.** If \(D\le M/K\) (including \(D\le0\), clipped to
\(\theta=0\)), then \(n(\theta)=0\) and \(L=0\) **exactly**. The concave
formula is strictly negative when \(0<D\le M/K\), so zero-branch parents
**must be excluded** from the Jensen sum of Section 3 — including them via
the formula would break the upper-bound direction. `[EXACT]` Tested on
nine-sign at \(v=17/20,9/10\) (\(0<D\le M/K\), formula negative),
\(v=19/20\) (\(D=0\)), \(v=1\) (\(D<0\)); on capped-nine-peak **every**
b-regime parent is zero-branch (\(v_*>bF/H\), so \(D<0\) throughout).

**c-regime.** Here \(L=L_1+L_2\) splits:
- \(L_1=p(v-c)n(\theta_c)\) with \(D_1=q\theta_c=\max(0,qc-p(v-c))\) affine
  in \(v\) (slope \(-p\)). Positive sub-branch \(M/K<D_1\le qc\):
  \(L_1=(qc-D_1)(K-M/D_1)\) exactly — the **same concave family** with
  \(A_1=qc\). Zero sub-branch (\(\theta_c\le h\) or clipped): \(L_1=0\)
  exactly. `[EXACT]`
- \(L_2=s(v-b)n(\theta_b)\) with \(\theta_b\in[c,b]\): an envelope value on
  \([c,b]\), which has **no closed concave form** (Section 4, U3). Only the
  monotone bound survives: since \(n\) is nondecreasing,
  \[
  0\le L_2\le s(v-b)N_b,\qquad N_b:=n(b),
  \]
  and \(L_2>0\) at every c-parent (\(\theta_b\ge c>h\)). `N_b` depends only
  on the low prefix (ranks \(0,1,2\)), not on the live suffix. `[EXACT]`

## 3. Exact Jensen deficit and the uniform aggregate bound

**Lemma (exact deficit identity).** Let \(L(D)=(A-D)(K-M/D)=KA+M-KD-MA/D\).
For any weights \(w_i\ge0\) with \(W=\sum w_i>0\) and any \(D_i>0\), put
\(\bar D=\sum w_iD_i/W\). Then
\[
\boxed{\;\sum_i w_iL(D_i)=W\,L(\bar D)-MA\underbrace{\sum_i
 w_i\frac{(D_i-\bar D)^2}{D_i\bar D^2}}_{=:J\ \ge\ 0}.\;}
\]
*Proof.* \(\sum w_iL(D_i)=W(KA+M-K\bar D)-MA\sum w_i/D_i\) and
\(WL(\bar D)=W(KA+M-K\bar D)-MA\,W/\bar D\), so the difference is
\(-MA\big(\sum w_i/D_i-W/\bar D\big)\). Expanding
\((D_i-\bar D)^2/(D_i\bar D^2)=D_i/\bar D^2-2/\bar D+1/D_i\) and summing
gives \(\sum w_i/D_i-W/\bar D=J\). \(\square\) `[EXACT]`

Because \(D(v)=bF-Hv\) is affine, \(\bar D=bF-H\bar v\) with
\(\bar v=\sum w_iv_i/W\): **the aggregate equals \(W\) times the charge at
the weighted-mean parent, minus the deficit**, and
\(J=H^2\sum w_i(v_i-\bar v)^2/(D_i\bar D^2)\) — spreading parents apart
strictly lowers the aggregate at fixed mean. The same identity holds for the
\(L_1\) family with coefficient \(Mqc\) and slope \(-p\).

**Theorem (uniform aggregate bound).** For **any** finite set of b-regime
positive parents and **any** nonnegative weights,
\[
\sum_v w_vL(v)=W\,L(\bar D)-MA\,J\le W\,L_{\max}-MA\,J\le W\,L_{\max},
\qquad L_{\max}=\big(\sqrt{KA}-\sqrt M\big)^2,
\]
by AM–GM on \(KD+MA/D\). The constants depend only on
\((q,p,s,c,b,M,K)\): no live count, live cost, parent set, or weight vector
enters. `[EXACT]` Tested with fixed and 20 seeded random weight vectors on
two nine-cost sellers; the mean parent \(\bar v\) replays through the engine
with charge exactly \(L(\bar D)\).

**Full mixed-regime aggregate.** Let \(C\) be the c-regime parents, \(C^+\)
those with \(D_1>M/K\), \(B^+\) the b-regime positive parents, \(B^0\) the
b-regime zero parents (contribute exactly \(0\), excluded from both Jensen
sums). Then for any weights,
\[
\begin{aligned}
\sum_{\text{live parents}} w_vL(v)
&=\big[W_{C^+}L_1(\bar D_1)-Mqc\,J_1\big]
 +\sum_{C}w_vL_2(v)
 +\big[W_{B^+}L(\bar D_B)-MA\,J_B\big]\\
&\le W_{C^+}L_{1\max}+sN_b\,W_C(\bar v_C-b)+W_{B^+}L_{\max},
\end{aligned}
\]
where \(L_{1\max}=(\sqrt{Kqc}-\sqrt M)^2\) and
\(\sum_Cw_vL_2(v)\le sN_b\sum_Cw_v(v-b)=sN_bW_C(\bar v_C-b)\) is affine in
the c-regime mean parent. `[EXACT]` Tested exactly on pair-nine (zero-width
engine values) and interval-rigorously on nine-sign.

**Per-parent uniform bound.** Every live parent satisfies
\(L(v)\le L_{1\max}+s(v-b)N_b\) (c-regime), \(L(v)\le L_{\max}\)
(b-positive), \(L(v)=0\) (b-zero); regime-free,
\(L(v)\le L_{\max}+s(1-b)N_b\).

## 4. Unfolding: denominator and running-max selections

**U1 — denominator absorption.** `[EXACT]` The recursion contributes
\(\psi(v)=K+(L(v)+\text{live}(v)-M)/E(v)\); the inactive summand is
\(L(v)/E(v)\). For any weights, reweighting \(w'_v=w_v/E(v)\) gives
\[
\sum_v w_v\frac{L(v)}{E(v)}=W'L(\bar D')-MA\,J',
\]
with the same identity and bound — the denominator only reweights and does
not break the aggregate. Tested exactly on nine-sign (parents
\(3/5,29/40,4/5\), weights \(1,2,3\)). At parents with no live cost below
\(v\), \(\psi(v)=K+(L(v)-M)/E(v)\) holds exactly (engine zero-width,
tested at \(v=3/5,5/8\) on nine-sign).

**U2 — exactness below \(c\).** `[EXACT]` For \(0<u\le c\) there are no
positive-cost children, \(\psi(u)=K-M/(qu)\) is strictly increasing, and
\(n(u)=\max(0,K-M/(qu))\) **exactly** — the running max adds nothing below
\(c\). Hence the b-regime charge and \(L_1\) are exact at every parent (engine
zero-width intervals asserted throughout).

**U3 — running-max gap on \([c,b]\).** `[OBSTRUCTION]` On \([c,b]\) the
envelope can select an interior peak strictly above the raw source at the
cutoff, so \(L_2\) has no endpoint/raw closed form and joins no Jensen
aggregate. Exact nine-cost replay on capped-nine-peak (low-two-envelope
§1.4): with \(v_a=153/2200\), \(v_b=41/550\),
\[
\text{raw}(v_a)=\tfrac{10121604577}{2842317000}
>\text{raw}(v_b)=\tfrac{2831639477}{801465000},
\quad\text{yet engine }n(v_b)\ge3.57396164278754>\text{both}.
\]
At the c-parent \(v_2=128389/659879\) whose b-cutoff is exactly \(v_b\),
\(L_2=s(v_2-b)n(v_b)\) exceeds every raw evaluation at the cutoff. Also the
below-\(c\) formula \(K-M/(q\theta)\) fails exactly on \((c,b)\) (pair-nine,
zero-width engine values). Only the monotone \(N_b\) bound survives.

**U4 — regime-boundary jump at \(v_*\).** `[EXACT]` At \(v=v_*\) the
qualifier \(r=1\) holds with equality, so \(\theta_b(v_*)=c\); immediately
right, the common cutoff is \(\theta_c(v_*)<c\). Thus \(\theta_b\) jumps
down by \(r(v_*-c)\) and \(L\) jumps down by exactly
\[
 s(v_*-b)\big(n(c)-n(\theta_c(v_*))\big)
 =s(v_*-b)\frac Mq\Big(\frac1{\theta_c(v_*)}-\frac1c\Big)>0.
\]
Exact values: pair-nine at \(v_*=119/190\), jump
\(=6809733747/609885356032\) (\(\theta_c(v_*)=71/760\)); nine-sign at
\(v_*=521/898\), jump \(=2198911211/17933400000000\)
(\(\theta_c(v_*)=29889/89800\)). Any unfolding across \(v_*\) — e.g.
differentiating an aggregate in \(v\) — must be one-sided.

**U5 — frozen-tree cancellation (interpretation superseded by Section 8).** `[OPEN]` pinpoint. In the
TERMINAL_GLOBAL unfolding convention the local equation at a selected node is
\(L_v(n_v-K)=-d+\sum_i g_{vi}n_{\text{child}}\) with weights
\(w_{\text{child}}=w_{\text{parent}}\,g/L_{\text{child}}\), so
\(w_{\text{parent}}g=w_{\text{child}}L_{\text{child}}\): each inactive edge
term \(w_vL(v)/q\) at a live parent either vanishes (zero-score child,
frontier term \(0\)) or converts, via the child's own selected-node equation,
into that node's local source \(w_t(KL_t-d)\) plus deeper edge terms. The
net inactive contribution therefore lives in the **inactive nodes' local
sources**, not in the live-parent edge aggregate that Section 3 bounds — and
\(KL_t-d\) can be negative. The aggregate bound controls the cancelling
quantity, not the net contribution. The direct inactive score part is exactly
\(L(1)\) (bounded per-parent); converting the indirect part (inside live
envelope values) additionally requires live-child feedback, the attaining
high-equality cancellation, and tangent-side cutoff admissibility — all open
(low-two-envelope §4, mean-tangent-ties §6).

**U6 — the argmax selection is driven by full \(\psi\).** `[OPEN]` pinpoint.
The running-max selection at a live cutoff is determined by the full
\(\psi\) (live terms, denominator, \(M\)), not by the inactive summand; the
Section 3 bound is weight-agnostic precisely because it cannot see the
selection. The U3 replay shows selections can be interior, where the parent
regime differs from the cutoff's regime.

## 5. Exact nine-cost examples

All at \(K=T_1\), two inactive positive ranks, six live ranks, high contact
and \(h<c\) verified exactly, ranks 1–2 inactive at the root with
\(L(1)=0\), live root cutoffs \(\ge b\) with positive score (qualifier
\(r_i\ge2\) by high contact, so \(n(\theta_i(1))\ge n(c)>0\)).

| seller | \(c\) | \(b\) | coverage |
|---|---|---|---|
| pair-nine | \(1/10\) | \(1/5\) | c / b-positive / b-zero parents; monotone low prefix; \(bF=H\) so \(D(v)=H(1-v)\); \(v_*=119/190\), \(v_z=242627647/326698434\) |
| capped-nine-peak | \(3/55\) | \(1/11\) | c-parents all have \(L_1=0\) (\(\theta_c\le h\)); **all** b-parents zero-branch (\(D<0\)); nonmonotone low prefix (U3 host) |
| nine-sign | \(1/3\) | \(9/20\) | all regime types incl. \(0<D\le M/K\), \(D=0\), \(D<0\); \(v_*=521/898\), \(v_z=100806449/120999420\) |

**nine-sign** is the low-two-envelope §3.4 sign seller extended to nine
costs: the single live atom \((2/3,1/20)\) is split into six atoms symmetric
about \(2/3\) with masses \(1/120\), preserving \(q,p,s,c,b,F,W,M\) exactly
(\(M=14143/60000\), \(A=13507/60000\)), so the §3.4 charges carry over:
\(D(3/5)=63/400\), \(L(3/5)=114434975429/567000000000\),
\(D(29/40)=81/800\), \(L(29/40)=24306113531/91125000000\).

**Displayed Jensen instance** (nine-sign, parents \(3/5\) with weight 3 and
\(29/40\) with weight 1): \(W=4\), \(\bar v=101/160\),
\(\bar D=459/3200=bF-H\bar v\),
\[
3L(\tfrac35)+L(\tfrac{29}{40})
=\tfrac{4450886694319}{5103000000000}
=4\,L(\bar D)-MA\,J,\quad
L(\bar D)=\tfrac{3830514825163}{16524000000000},\quad
J=\tfrac{10000}{9639},\quad MA\,J=\tfrac{191029501}{3470040000},
\]
and the aggregate \(\approx0.87221\le4L_{\max}\approx1.07707\)
(\(L_{\max}\approx0.26927\), bracketed exactly by integer square roots).

## 6. What is proved, what remains open

Proved `[EXACT]`: the per-parent regime split and exact charges of §2; the
deficit identity and the uniform aggregate bounds of §3 (any parents, any
weights, mixed regimes); U1, U2, U4 of §4. Pinpointed `[OBSTRUCTION]`/`[OPEN]`:
\(L_2\) admits no concave closed form (U3); the frozen-tree unfolding
cancels the live-parent edge aggregate against inactive-node local sources
(U5); the argmax selection is invisible to the bound (U6); and the conversion
to a full attaining-seller exclusion still needs live-child feedback,
high-equality cancellation, and tangent-side admissibility.

## 7. Reproduction

```sh
cd unified-k/general-lab/aggregate-low-two
python3 -B verify_aggregate_low_two.py
```

Run without `-O`. The script uses only the Python standard library plus a
read-only import of `unified-k/breaker/canonical_k.py`. Proof assertions use
exact `Fraction` arithmetic and integer-square-root enclosures; floats appear
only in diagnostics. It checks the seller hypotheses, regime grids on all
three sellers, exact b-regime charges and the \(\psi\) decomposition, the
zero-branch exclusion, both c-regime sub-branches, the Jensen identity and
uniform bound under fixed and 30 seeded random weight vectors, denominator
absorption, mixed-regime aggregates on two sellers, the exact \(v_*\) jumps,
and the running-max obstruction. Output is pinned in
[results.txt](results.txt). No git operations or delegated workers were used;
only this directory was written.

## 8. Correction to U5 — stop at the first inactive edge

The cancellation in U5 does not invalidate the aggregate bound. In the
selected tree, keep the root and all occurrences reached exclusively by
live edges, stopping before every inactive edge. For the normalization
of U5 let the root have weight one. Sum the selected-node equations over
this retained set R with their original weights. Every internal term
cancels, leaving exactly

    L_root n_root = sum_R w_v (K L_v - d) + sum_R w_v L(v)/q.

Here zero-score children are omitted, and the root equation is assumed
selected. For an external high test, apply this identity separately below
each positive live child with its incoming weight and add the direct
low term once. A selected value at or below b must be treated as a
boundary term unless covered by the parent formula. Equivalently, summing
over a complete discarded positive subtree telescopes its signed local
sources to the incoming edge contribution. Negative individual sources
do not change that equality. Thus the mixed bound of Section 3 does
control the stopped contribution on eligible parents. The remaining
problem is a joint bound on the retained sources and the weighted low
terms uniform over selections. No exclusion follows yet.

## 9. Stop also at the low plateau

Use the external high test S and unnormalized E of
[the audit](../stopped-low-two/README.md), with root weight one.
Put N = n_K(b). At each live edge with cutoff t >= b, stop if
n_K(t) = N. Otherwise choose a maximizing argument v <= t.
Monotonicity gives n_K(u) <= N for every u <= b, so every such
selected v is strictly above b. This uses the inherited existence
of maximizing arguments and live-cutoff placement. An irrational
maximizer is admissible in this identity.

Let R contain the root and these expanded occurrences only. Write
G(v) for the sum of all outgoing live gains and P(v) for the sum
of those stopped on the plateau. With w_child = w_parent g/E(child),
the external test satisfies

    S = sum_R w [L(v) + N P(v)] + sum_nonroot w [K E(v) - M].

There is no source at the external root. Since
sum_R w (G-P) = sum_nonroot w E(v), subtraction gives

    S = sum_R w [L(v) + N G(v)] + sum_nonroot w [(K-N) E(v) - M].

This eliminates the unknown plateau classification from the summands.
In particular E(v) = F v - W + G(v) for v>b. Thus the nonroot
summand is L(v) + K G(v) + (K-N)(F v-W) - M.
All expanded arguments have zero running-max gap. This identity does
not apply to a tree expanded at nonmaximizing cutoffs. Uniform control
of the weighted sum over all selections remains open.
