# Audit of the PAIR_TRANSFER prerequisite chain

**Reviewed version.** [PAIR_TRANSFER.md](PAIR_TRANSFER.md), the 99-line version including
"Direct two-atom calculation answering AUDIT_LOW_PAIR O1 and O2" (SHA-256
`f9bae5b4c15b12967755cda2682b39654509be88820046c63121a8b0da862efc` at review time).
The earlier 56-line draft changed during this audit; this report does not audit that draft as current.

**Scope.** The attaining-`k=8` prerequisites, their normalization, and their dependency direction.
No git or delegation and no long certificate replay. I ran
[check_pair_transfer.py](check_pair_transfer.py), which printed
`PASS uniform slack 551/2450000` and `PASS two-atom identities 243`.

## Verdict

**Conditionally valid; no circularity found.** At an attaining eight-cost seller, the actual-odds
bound, high equality, and prefix score ceiling follow directly from the canonical attaining-pair
framework. The conclusions `l=2` and `Q>49/64` follow from the cited wave3 results only after
expanding the compressed raw-record/live-count argument given below. They are not consequences of
`WEIGHTED_PENALTY.md` alone, and they remain conditional on that upstream computer-assisted chain.

I found no unavoidable `q`, `Q`, `K`, or high-score normalization mismatch after translating the
notation explicitly. There are, however, several collisions that must not be read literally as one
common notation. The current direct two-atom appendix is important: it avoids both the unproved
two-atom physical premise `w<c` and the one-inactive multiplicative strictness sharpening. The earlier
Jensen paragraph is stale because the appendix expressly replaces it.

## 1. Attaining-seller normalization, high equality, and score ceiling

Use [continuous/ADJACENT.md](../../continuous/ADJACENT.md) §§1–2 and
[finite-support/THEOREM.md](../../finite-support/THEOREM.md) (B)–(F). At an adverse-tie attaining
pair with exactly eight distinct seller costs, put

\[
 \lambda=1-\gamma_8,\qquad K=\frac{\gamma_8}{1-\gamma_8},\qquad n_K=N_K/\lambda,
 \qquad K+1=1/\lambda .
\]

This is the convention in [EXPOSURE.md](../wave3/teamB_localization/EXPOSURE.md):42–53, not the
strict-failure convention `S>1` in `PREFIX_REDUCTION`.

### High equality

ADJACENT §2 proves that the canonical test passes at the attaining target and that every positive-mass
high type `H` satisfies

\[
 \sum_i \Delta_i(H)N_K(T_i(H))=\lambda H .
\]

After scaling `H` to one and dividing by `λ`, this is exactly

\[
 J:=\sum_{i=1}^{7}f_i(1-c_i)n_K(\theta_i(1))=1 .
\]

EXPOSURE also states that every maximizing choice, including ties, gives a worst buyer. Thus the
final contradiction in PAIR_TRANSFER must be against **`J=1`**, not against a strict finite-test
violation `J>1`.

### Prefix score ceiling

The passing canonical test gives `N_K(c_7)≤1`; ADJACENT §2 in fact proves `N_K(c_7)<1` at an
attaining pair. Since `n_K=N_K/λ` is nondecreasing,

\[
 n_K(z)\le n_K(c_7)\le 1/\lambda=K+1
\]

through the original prefix. This direct attaining-pair argument does **not** need top-atom
conditioning or the seven-cost guarantee. Those belong to the strict-failure derivation in
[seven-cost/SHARP.md](../../seven-cost/SHARP.md):49–63 and to other parts of the cone proof.
Confusing `N_K≤1` with `n_K≤K+1` would be a normalization error; the documents' `n=N/λ` convention
avoids it.

### Actual `K` versus the two constants `k` and `T`

The rational eight-cost witness gives an upper bound on `γ_8`, hence on the **actual** attaining odds:

\[
 K\le K_w<K_{\rm hi}
 =\frac{45436146362329342}{10^{16}}
 <\frac{568}{125}=:k .
\]

The bracket is recorded in [witnesses_k8_9_10.json](../breaker/witnesses_k8_9_10.json):174–179 and
the witness-versus-infimum warning is in [unified-k/README.md](../README.md). I checked the last
inequality and the induced welfare-ratio inequality in exact rational arithmetic. This argument uses
`γ_8≤τ_w`; it does not assume `γ_8=τ_D^{(8)}`, exact knowledge of `K_D^{(8)}`, or H4. For `k=8`, no
additional decreasing-benchmark claim is needed.

Separately,

\[
 T=K_*=\frac{462573}{100000}=4.62573>k=4.544
\]

is the seven-cost cone parameter of [INACTIVE-ONE.md](../../seven-cost/INACTIVE-ONE.md):3,88–109.
Thus `K+1` is the actual prefix ceiling, while `T+1` in PAIR_TRANSFER is only a padded comparison
coefficient. The seven-cost theorem's **one-inactive, seven-cost hypothesis** is not being applied to
the eight-cost three-atom prefix; only its certified algebraic cone inequality is imported.

## 2. Exact route to `l=2`

Let `l` be the last inactive positive high rank, with `l≥1` in the inactive branch. Raw wave3 profits
are

\[
 Y_i^{\rm raw}=\frac{F_i(1-c_i)}{f_0}.
\]

The required chain is as follows.

1. **Identify the inactive block.** `LIVE_BLOCK` uses `INACTIVE_TRANSFER` to get `h<c_1`, then
   identifies the inactive ranks with the first raw record block. If `r_0` is the least global
   raw-profit maximizer, then `l=r_0`. The least-index/adverse-tie convention is essential.
   [LIVE_REVIEW.md](../wave3/teamB_localization/LIVE_REVIEW.md) calls this compression
   under-justified; the reserve-independence and single-switching-point steps should be cited,
   not skipped.
2. **Count live ranks.** `LIVE_BLOCK` excludes one and two live ranks;
   [THREE_LIVE.md](../wave3/teamB_localization/THREE_LIVE.md) excludes exactly three;
   [JOINT_GAIN.md](../wave3/teamB_localization/JOINT_GAIN.md):45–55, with `LIVE_JENSEN` and its
   predecessors, excludes exactly four. Hence at least five of the seven positive ranks are live,
   so `7-l≥5`, or `l≤2`.
3. **Exclude `l=1` by the exhaustive raw split.**

| Raw relation at high value one | Record-block consequence | Cited exclusion |
|---|---|---|
| `Y_1^raw > max_{i>1}Y_i^raw` | `r_0=1`, hence `l=1` | `STRICT_RECORD` |
| `Y_1^raw = max_{i>1}Y_i^raw` | least maximizer is still rank 1, hence `l=1` | `SHARED_RECORD` outer intervals plus `WEIGHTED_PENALTY` central interval |
| `Y_1^raw < max_{i>1}Y_i^raw` | `r_0≥2`, hence `l≥2` | remaining bypass branch |

Consequently the only inactive possibility left by all the cited results is

\[
 \boxed{l=2,\quad\text{five live positive ranks }c_3,\ldots,c_7.}
\]

Moreover `Y_2^raw>Y_1^raw` and `Y_2^raw≥Y_i^raw` for `i>2`; ties among the second and later bids
remain allowed. The fully active case `l=0` is separate and is not covered by this argument.

**Finding P1 (documentation/load-bearing citation).** JOINT_GAIN's sentence "WEIGHTED_PENALTY
excludes `l=1`" is not sufficient as written; `JOINT_GAIN_REVIEW.md` O3 already flags this.
`WEIGHTED_PENALTY` excludes a weak first raw maximum under the `INACTIVE_STATIONARY` hypotheses.
One must combine that with LIVE_BLOCK's record-block identification and the live-count results, as
above. [AUDIT_C2.md](AUDIT_C2.md) §2 gives the same expanded split.

**Finding P2 (conditional upstream tie premise).** [WEIGHTED_REVIEW.md](../wave3/teamB_localization/WEIGHTED_REVIEW.md)
O1 leaves the tie-bonus premise as its single open item. The needed cutoff fact can be stated
explicitly: in the shared-maximum case, a later bid ties rank one; immediately above `c_1` that tied
bid strictly beats the reserve bid, while at `c_1` rank two is missed. Hence `θ_2(1)=c_1`, even when
`Y_2<Y_1=Y_3`, and `E(c_1)=f_0c_1`, giving the required denominator `R`. This addresses the
specific premise gap without assuming that rank two itself is tied. It does not re-certify the
upstream interval run or its other analytical reductions.

The `LIVE_REVIEW` radial-scope objection for `l=0` is irrelevant to this inactive `l=2` branch.
Its `q`-versus-`F` normalization objection is addressed in §4 below.

## 3. Exact route to `Q>49/64`

In wave3, `Q=f_0/F_l`. At `l=2`, `F_l=F_2`, so `0<Q<1`. [FIVE_CONTACT.md](../wave3/teamB_localization/FIVE_CONTACT.md)
first assumes exactly five live ranks and then specializes to two inactive ranks. Its stronger
two-rank mean estimate uses the raw strict relation `Y_2^raw>Y_1^raw` obtained above.

The coverage is:

| Result | Covered `Q` interval |
|---|---|
| `SEPARATION` | `Q≤117/200=0.585` |
| `verify_five_general.cpp` | `[37/64,3/4]=[0.578125,0.75]` |
| `verify_five_pair.cpp` | `[3/4,49/64]=[0.75,0.765625]` |

Since `37/64<117/200`, the first two intervals overlap; the next two abut at `3/4`. Their union
covers every physical `Q≤49/64`, including the closed endpoints. Therefore `Q>49/64` strictly.
[FIVE_CONTACT_REVIEW.md](../wave3/teamB_localization/FIVE_CONTACT_REVIEW.md) records the analytic
and interval review and the PASS counts; I did not replay those long runs.

[PREFIX_BUDGET.md](../wave3/teamB_localization/PREFIX_BUDGET.md) subsequently strengthens this to
`Q>51/64`, but PAIR_TRANSFER does not need that stronger result. In particular, it imports only
LOW_PAIR's notation and estimate through `n(b)`, not LOW_PAIR's final ratio-specific sufficient
condition based on `Q>51/64`. Thus the load-bearing documentation objections O1–O2 in
`PREFIX_BUDGET_REVIEW.md` are not additional prerequisites of the present `Q>49/64` route.

## 4. Normalization dictionary and boundaries

The following distinctions are necessary for a literal reading of the chain.

| Symbol | wave3 meaning | LOW_PAIR/PAIR_TRANSFER or seven-cost meaning | Audit result |
|---|---|---|---|
| `q` | `f_0` | `q=F_2=f_0+f_1+f_2` in LOW_PAIR | Different quantities; translate before comparing formulas. |
| `Q` | `f_0/F_l` | `f_0/q=f_0/F_2` at `l=2` | Same after translation. |
| `u,v` | not the FIVE_CONTACT mass notation | `u=f_1/F_2`, `v=f_2/F_2` | `Q+u+v=1`. |
| `w` | FIVE_CONTACT also uses `w=f_2/F` as a mass | `w=uc+vb=(f_1c+f_2b)/F_2` | PAIR_TRANSFER's `w` is LIVE_BLOCK's conditional mean `μ`, not FIVE_CONTACT's mass `w`. |
| `h` | `H/(Kf_0)` in LIVE_BLOCK/LOW_PAIR | `ξ/(M+ξ)` in INACTIVE-ONE §3 | Unrelated quantities; rename one to avoid a real notation collision. |
| `Y_i` | raw `F_i(1-c_i)/f_0` | aligned active-block `(1+ξ)\bar Y_i` in INACTIVE-ONE | Raw bypass does not imply unordered aligned cone ratios; see [AUDIT_C2.md](AUDIT_C2.md) §§1,3. |
| `K,k,T` | actual attaining odds `K` | uniform bound `k=568/125`; cone parameter `T=462573/100000` | `K<k<T`; do not substitute one for another silently. |
| `H` | actual seller mean | `H_aligned` is the aligned mean; `H_i` are score majorants | Three different uses must remain distinct. |

The low-prefix boundaries also need to be stated. LIVE_BLOCK gives `b=c_2=c_l`, first live cutoff
`\bar s≥b`, and `w=μ≤(1-Q)b`. More directly from the definitions,

\[
 0<Q<1-\frac wb=Q+u\left(1-\frac cb\right)≤a
 =1-\frac w{\bar s}<1 .
\]

Hence `0<w<b<1`, `ξ=w/(1-w)>0`, and `a>0`. The first inequality is strict, not merely `Q≤1-w/b`.
Also `g_d≥n(c)>0` gives `t_d=1-g_d/T∈(0,1)`; positivity of `H_aligned` gives the lower endpoint.
No truncation at `t_d=1` is needed.

**Finding P3 (missing boundary in a two-atom reading).** The scalar assumptions do not imply `w<c`.
For example, `Q=4/5`, `u=1/100`, `v=19/100`, `c=1/10`, `b=9/10` give `w=43/250>c` while satisfying
`Q>49/64` and `Q+u+v=1`. This is only a scalar example, not an attaining-seller witness. It shows
why one cannot silently invoke INACTIVE-ONE's physical two-atom inequality `0<w<c`.

The current direct appendix does **not** need that inequality. It computes the actual three-atom
denominator once, using `Qz+u(z-c)+v(z-b)=z-w` for `z≥b`, and then proves the two low-numerator
identities algebraically. I checked those identities in exact rational arithmetic, including a case
with `w>c`. Thus P3 is a warning against the shorter Jensen citation, not a counterexample to the
current appendix.

## 5. Cone use, strictness, and circularity

The aligned suffix coordinates, not the raw wave3 `Y_i`, are the coordinates certified by the
seven-cost cone. First-maximizer block maxima are weakly decreasing as the eligible suffix shrinks,
so active-suffix bypasses do not themselves take the aligned ratios outside `[0,1]`.

At the `Q` threshold, the additive slack used by PAIR_TRANSFER is

\[
 \eta=T-k-\frac{kuv}{Q}
 >T-k-k\frac{225}{4\cdot64\cdot49}
 =\frac{551}{2450000}>0 .
\]

Here `u+v=1-Q`, `uv≤(1-Q)^2/4`, and `(1-Q)^2/Q` is decreasing on `(0,1)`. The updated scalar script
reproduced this exact value and 243 two-atom identity checks.

The current appendix's variance identity has the correct sign: the sum is bounded by

\[
 \xi T\left[(1-t)(B_it-1)-B_iλ_cλ_b(t_c-t_b)^2\right],
\]

and dropping the nonpositive variance term gives the single-`t` cone expression. Strictness then
follows from the additive `η`, with `S=ΣW_i>0`, as

\[
 J≤1-\frac{\eta qS}{1+ξ}<1 .
\]

This contradicts the attaining high equality `J=1`. The one-inactive multiplicative sharpening
`J≤(K+1)/(K_*+1)` is unnecessary; relying on it would reopen AUDIT_LOW_PAIR O2.

**Finding P4 (current-version presentation).** The main text still says to apply LOW_PAIR's Jensen
argument, while the appendix says that it replaces that appeal. The appendix should be marked as the
governing derivation and the earlier appeal removed or explicitly superseded. AUDIT_LOW_PAIR O1–O2
should not be cited against the current appendix without checking these new identities; conversely,
the earlier Jensen paragraph alone does not close them.

**Circularity check.** The dependency direction inspected is

`ADJACENT/THEOREM → EXPOSURE/TERMINAL_GLOBAL → LIVE_BLOCK → inactive-record and live-count results
→ JOINT_GAIN → FIVE_CONTACT → PAIR_TRANSFER`,

with the independent rational witness supplying `K<568/125` and
`seven-cost/INACTIVE-ONE` supplying only the downstream cone inequality. I found no wave3
back-reference to LOW_PAIR or PAIR_TRANSFER and no route by which the eight-cost transfer proves its
own witness, live-count, `Q`, high-equality, or score-ceiling prerequisite. The conclusion is therefore
conditional, but not circular on the cited dependency graph.

## Disposition

- Accept `K<568/125`, high equality `J=1`, and `n_K≤K+1` directly in the attaining-pair normalization.
- Accept `l=2` and `Q>49/64` only with the expanded raw-record/live-count chain and the upstream
  wave3 reservations attached.
- Use the normalization dictionary above; in particular, do not conflate the two `q`'s, two `h`'s,
  raw/aligned `Y`'s, or actual/padded score ceilings.
- Use the current direct two-atom appendix for the cone transfer and additive strictness; remove or
  supersede the stale Jensen appeal.
- Do not describe the result as an unconditional global eight-cost proof. It excludes the stated
  inactive attaining branch only if all cited upstream results and the seven-cost cone certificate
  are accepted.
