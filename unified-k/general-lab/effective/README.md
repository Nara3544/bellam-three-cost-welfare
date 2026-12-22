# Effective threshold for the eventual unrestricted staircase theorem

**Scope.** [continuous/rate/THEOREM.md](../../../continuous/rate/THEOREM.md) proves that there exists an integer $k_1$ such that for every $k\ge k_1$ every attaining seller (against the one-high buyer of [ADJACENT §2](../../../continuous/ADJACENT.md)) is an **exact** equal-revenue staircase: $n=k-1$ positive nodes, $(H-c_i)F_k(c_i)=H-T_k$, and the zero node has strictly larger high profit. The proof specifies neither $k_1$ nor the finite-$k$ mesh. This note turns that **eventual** theorem into an **effective threshold scheme**: it identifies every nonconstructive step of the theorem's own proof, derives an explicit bound for the key drop-localization step (Motion 1–2 interface, §2), and separates the **activation** threshold (when any strict drop is provably confined to a window where the potential $K$ is uniformly negative) from the **full-result** threshold (when the Motion-3 contradiction actually closes and the §4 endpoint claims hold).

**Status labels.** `[PROVED]` = proved here from cited sources, with certified constants replayed exactly; `[CONDITIONAL]` = valid given explicitly named input error levels whose quantitative proofs remain open; `[INPUT]` = inherited non-effective threshold, cited not re-derived.

**Units.** $T=1$ units throughout (top seller cost $1$, $H\approx2.1198357$, switch $a\approx0.1347338$, $g=\Gamma\approx0.8015037$), matching [LIMIT.md](../../../continuous/rate/LIMIT.md), [CONTACT.md](../../../continuous/rate/CONTACT.md), [NUMERIC.md](../../../continuous/rate/NUMERIC.md). To convert lengths to $H=1$ units divide by $H$.

---

## 1. What already exists (not duplicated here)

| Existing threshold / analysis | Scope | Relation to this note |
|---|---|---|
| [wave3/teamD EFFECTIVE_K1_ANALYSIS.md](../../wave3/teamD_effective_and_audit/EFFECTIVE_K1_ANALYSIS.md) | Chain-wide ledger `LIMIT→CONTACT→THEOREM` (rows L1–L6, C1–C5, T1–T3) with **heuristic float** estimates: $k_{\rm contact}\approx10^6$–$10^8$ (sharpened) / $\gtrsim10^{11}$ (literal), Motion-3-only $n\gtrsim5/33/5280$, $j{=}2$ plateau | Cited as the source of the **input error levels** below. Its T1/T2 rows sketch the motion errors only as floats (e.g. "$e_2\le0.90$ keeps $c_j\le0.55$"); no certified constants, no localization lemma, no activation/full split. **Not re-derived here.** |
| [general-adjacent/effective-order](../../../continuous/general-adjacent/effective-order/README.md) ($k\ge12{,}501$ diagonal witness) and [full-finite-order](../../../continuous/general-adjacent/full-finite-order/README.md) ($k\ge8$ diagonal order) | **Diagonal family only** | Different object (diagonal threshold trees, not unrestricted sellers). Out of scope; not touched. |
| [eight-lab/order-split-witness-cap](../../eight-lab/order-split-witness-cap/README.md) | Exact unrestricted result through $k=8$ | Unaffected; this note asserts no finite-$k$ value. |
| [RATE.md](../../../continuous/RATE.md) §1 | Universal bounds $T_k\le R_0=10H/11$, $b_k\le120$, $G_k(0)\ge1/11$ | Inputs, cited. |

**What this note adds (new):** (i) a ledger of the nonconstructive steps **intrinsic to THEOREM.md §§1–4** (teamD's ledger covers the chain rows and touches the theorem's own rows only heuristically); (ii) an explicit **drop-localization lemma** with **certified** constants $\mu$, $y_*$, $M(\delta)$, $m(\delta)$, $\kappa(\delta)$, $E(R_0)$ — exact interval replay, where only float estimates existed; (iii) the **activation vs full-result** threshold distinction with explicit inequalities; (iv) one fully explicit instance of the Motion-1/2 correction constant $e_R$. No new numeric $k_1$ is asserted.

---

## 2. Nonconstructive-step ledger for THEOREM.md

Rows marked `[INPUT]` are inherited from the CONTACT/LIMIT chain (teamD rows cited); the rest are intrinsic to the theorem's proof. "Explicit replacement" names the parameter introduced in §3.

| # | Step (citation) | Why nonconstructive | Explicit replacement |
|---|---|---|---|
| T-1 | "$B_i$ nonincreasing for sufficiently large $k$" (§1) | `[INPUT]` threshold $k_{\rm contact}$ (CONTACT §5; teamD C5) | $k\ge k_{\rm contact}$ |
| T-2 | Limiting properties of $E,N,J,K$: $(E^2J)'>0$, $K(a)=0$, $K<0$ on $(a,1)$, $J(a)<0$, zero of $J$ (§1, via [POSTING §4](../../../continuous/POSTING.md)) | Qualitative statements about the limit | Certified enclosures: $\mu>0$, unique $y_*$, $J(a-\varepsilon)<0<J(R_0)$, $\kappa(\delta)>0$ (§4 below, `[PROVED]` replay) |
| T-3 | "Suppose equality fails arbitrarily far out… pass to a subsequence $c_{j-1}\to x$, $c_j\to y$" (§2) | Pure compactness; no rate on $\|F_k-F\|_\infty$ or node positions | Work at fixed $k$ with explicit error levels (§3); no limits taken |
| T-4 | "$t$ has no uniform lower bound"; "bounds of CONTACT §2 apply uniformly over these choices (otherwise take a violating subsequence of choices)" (§2) | Nonconstructive uniformity over $t$ and over the perturbed prefixes $P$ | Input level $e_J(k)$ = sup over **all** motion prefixes of $\|J_{k,P}-J\|_\infty$ (§3, I3) |
| T-5 | Eq. (2): $\int(X-F_k)J_{k,P}=-\sigma u_it[J(c_i)+o(1)]$ (§2) | $o(1)$ hides $\|J_{k,P}-J\|$, oscillation of $J_{k,P}$ over the swept interval, endpoints | $e_J(k)$ + Lipschitz level $L_J(k)$ with $t\le1/k$ (§3, I3, I5); derived in §5(a) |
| T-6 | Eq. (3): $\|\mathcal R_{F_k}(P)-\mathcal R_X(P)\|=o(1)u_it$ (§2) | $o(1)$ hides derivative bounds on $T_P$ | Explicit $e_R(k)$ (§3, I4; one explicit instance derived in §5) |
| T-7 | "Divide by $u_it$ at each fixed $k$ and take the subsequential limits" (§2) | Sequential limit | Explicit $J(c_{j-1})\ge-\hat e(k)$, $J(c_j)\le\hat e(k)$ at each $k$ (§5(a)) |
| T-8 | "Strict increase of $E^2J$ forces $x=y$ and $J(y)=0$" (§2) | Qualitative; no window, no uniform $\kappa$ | **Localization lemma §5(b–d)**: explicit gap bound, window $W_\delta$, $\kappa(\delta)>0$ — the key step made explicit |
| T-9 | §3: "aggregate correction $\le Ct\sum_{i<j}u_i\beta_i=o(t)$" | Uses $\max_i\beta_i\to0$ with no rate; $C$ uncomputed | Input $\alpha_k=\max_i\beta_i$ + budget $B_3(k)$ (§3, I6; teamD T2) |
| T-10 | Eq. (4): $\int(X-F_k)J_{k,P}=-t\{K(y)+o(1)\}$ (§3) | $L^1$ convergence of $J_{k,P}$, uniform $F_k\to F$, $c_j\to y$ — all rateless | Input $E_K(k)$ (§3, I6) |
| T-11 | §3: node-$j$ correction "$\le C\{t(\beta_j+t)+u_jt\}=o(t)$" | Same | Inside $B_3(k)$ (teamD T2; [PROJECTION_AND_VARIATION.md](../../prover/PROJECTION_AND_VARIATION.md) eq. (15)) |
| T-12 | §3: "divide at each fixed $k$ by $t>0$ and pass to the subsequence… $K(y)\ge0$, a contradiction" | Sequential limit | Explicit inequality $K(c_j)\ge-(B_3(k)+E_K(k))$ vs $K(c_j)\le-\kappa(\delta)$ (§6) |
| T-13 | §4: "positive nodes approaching $s\in(a,1)$ by weak convergence and positive density" | No explicit mesh-gap bound | Input mesh-gap level (§3, I7) |
| T-14 | §4: "$HF_k(0)\to Hp>H-1$… strict initial drop for all sufficiently large $k$" | Needs explicit $\|F_k(0)-p\|$, $\|T_k-1\|$ | Input levels + explicit margin $\eta_0(k)$ (§6; teamD T3: gap $Hp-(H-1)\approx0.0760$) |
| T-15 | §4: "$a_k\to a>0$, $c_1>a_k$" | Needs explicit $a_k$, $F_k(c_1)>F_k(0)$ | Input levels (§3, I7) |

---

## 3. Input error levels (all `[INPUT]`, inherited from the CONTACT/LIMIT chain)

At each $k\ge k_{\rm contact}$ with contact structure (T-1) and all positive nodes in $[a-\varepsilon,R_0]$, $a-\varepsilon>\ell$ (CONTACT §5 with $\tau=a-\varepsilon$; T-2 domain), define:

- **(I3)** $e_J(k)$: sup over **all** comparison prefixes $P$ arising in Motions 1–3 (all $t$ in the explicit ranges) of $\|J_{k,P}-J\|_{L^\infty([a-\varepsilon,R_0])}$. Replaces T-4/T-5. (teamD C2/T1.)
- **(I4)** $e_R(k)$: constant with $|\mathcal R_{F_k}(P)-\mathcal R_X(P)|\le u_i\,t\,e_R(k)$ for both motions. Replaces T-6. One explicit instance, derived from the derivative display of THEOREM.md §2: with $\alpha_k=\max_i\beta_i$, $b_k=Q_k([0,R_0])$, and prefix bounds $\mathrm{Lip}(P)$, $\|P'\|_\infty$ on the active range,
$$e_R(k)\;=\;(1+b_k)\,H\big[\mathrm{Lip}(P)\,\alpha_k+(2+\alpha_k)\|P'\|_\infty\big],$$
since $|\partial_xT_P|\le \mathrm{Lip}(P)H\beta_i+H(2+\beta_i)\|P'\|_\infty$ a.e. and the swept $x$-interval has length $t$ against buyer mass $\le1+b_k$. (teamD T1 sketches the same estimate as a float.)
- **(I5)** $L_J(k)$: Lipschitz constant of $J_{k,P}$ on $[a-\varepsilon,R_0]$, uniformly over the motion prefixes. With the explicit choice $t\le1/k$ the swept-interval oscillation is $\le L_J(k)/k$.
- **(I6)** Motion-3 inputs: $\alpha_k$, $u_j$, $\beta_j$, the correction budget $B_3(k)$ (THEOREM §3; exact finite-$k$ form in [PROJECTION_AND_VARIATION.md](../../prover/PROJECTION_AND_VARIATION.md) eq. (15), teamD T2), and $E_K(k)\ge\big|\int_0^{c_j}F_kJ_{k,P}-K(c_j)\big|$ (replaces T-10). Both error budgets must hold uniformly over every admissible Motion-3 prefix and step.
- **(I7)** §4 inputs: explicit mesh-gap bound near each $s\in(a,1)$, $\|F_k(0)-p\|$, $\|T_k-1\|$, and bounds on $a_k$ (replaces T-13–T-15; teamD T3).

Define the combined motion error level
$$\hat e(k)\;:=\;\frac{L_J(k)}{k}+e_R(k)+e_J(k).$$

---

## 4. Certified limiting constants (exact replay)

[verify_effective_localization.py](verify_effective_localization.py) — pure stdlib, **no floating point anywhere**, outward-rounded integer interval arithmetic on the $10^{50}$ grid in the style of [verify_coefficient.py](../../../continuous/rate/verify_coefficient.py); certified inputs are the [FAMILY.md](../../../continuous/global/FAMILY.md) decimal bounds for $H,a,g$. It integrates the [NUMERIC.md](../../../continuous/rate/NUMERIC.md) §1 system in closed form ($W,Z,U,K_t,N$ have closed forms in $\exp,\log,V$; $P$ and the potential $K$ by mean-value-theorem cell enclosures on a 16,000-cell grid), anchored at the analytic fact $K(a)=0$ ([POSTING §4](../../../continuous/POSTING.md)), and certifies (with $\varepsilon=1/200$, $a-\varepsilon>\ell$ checked):

| Quantity | Certified bound | Meaning |
|---|---|---|
| $\mu=\inf_{[a-\varepsilon,R_0]}(E^2J)'$ | $\mu\ge 0.260847818776>0$ | strict increase of $E^2J$ (T-2, T-8) |
| $y_*$ (unique zero of $J$ on $[a-\varepsilon,R_0]$) | $y_*\in[0.356574302369,\;0.357078953354]$ | drop-localization center |
| $J(a-\varepsilon)$, $J(R_0)$ | $<0$, $>0$ (certified) | single-zero logic |
| $E(R_0)$ | $\le 1.644222241333$ | gap-bound numerator |
| gap coefficient $E(R_0)^2/\mu$ | $\le 10.364153288951$ | multiplies $2\hat e(k)$ in §5(b) |
| $M(\delta)=-\max_{[a-\varepsilon,\,y_*-\delta]}J$ | $\delta=1/20:\ \ge0.664958831269$; $\delta=1/10:\ \ge1.854249336180$; $\delta=1/5:\ \ge9.227160862877$ | activation, left side |
| $m(\delta)=\min_{[y_*+\delta,\,R_0]}J$ | $\delta=1/20:\ \ge0.397767325670$; $\delta=1/10:\ \ge0.647246295118$; $\delta=1/5:\ \ge0.904990563606$ | activation, right side |
| $\kappa(\delta)=-\max_{W_\delta}K$ | $\delta=1/20:\ \ge0.445618724536$; $\delta=1/10:\ \ge0.408784806266$; $\delta=1/5:\ \ge0.139345128175$ | full-result budget target |

Consistency checks inside the replay: $K(1)\in[-0.00115,0.00163]\ni0$ (analytic value $0$); $N(a)=0.062683366190$, $N(1)=0.846259914065$, $W(b)=3.654420827913$, $E(a)=0.076006057011$, $E(1)=0.717098842535$, $N'(a+)=5.483554645606$, $N'(1-)=0.351679832968$ — all enclosures contain the independently known values. All window constraints $W_\delta\subset(a,1)$ are asserted. Run (~15 s):

```sh
python3 -B unified-k/general-lab/effective/verify_effective_localization.py
```

---

## 5. Key step made explicit: the drop-localization lemma (`[PROVED]` given I3–I5)

**Lemma.** Fix $\varepsilon\in(0,a-\ell)$ and $\delta\in(0,\min(y_*-a,\,1-y_*))$. Suppose at some $k\ge k_{\rm contact}$: (i) contact structure holds and all positive nodes lie in $[a-\varepsilon,R_0]$ (so the swept intervals, of length $t<(c_j-c_{j-1})/2$, also stay inside $[a-\varepsilon,R_0]$); (ii) levels $e_J(k),e_R(k),L_J(k)$ of §3 hold uniformly over all motion prefixes. Then any strict drop $B_{j-1}>B_j$ ($2\le j\le n$) satisfies, with $\hat e(k)$ as above:

**(a)** $J(c_{j-1})\ge-\hat e(k)$ and $J(c_j)\le+\hat e(k)$.
**(b)** Gap: $c_j-c_{j-1}\le \dfrac{2E(R_0)^2}{\mu}\,\hat e(k)$.
**(c)** Window: if $\hat e(k)<M(\delta)$ and $\hat e(k)<m(\delta)$, then $c_{j-1},c_j\in W_\delta=(y_*-\delta,\;y_*+\delta)$.
**(d)** Potential: $K(c_j)\le-\kappa(\delta)<0$.

*Proof.* **(a)** Motion 1 with the explicit $t=\tfrac12\min\{1/k,\,(c_j-c_{j-1})/2,\,(B_{j-1}-B_j)/(2P_{j-1})\}$ moves the atom $u_{j-1}$ from $c_{j-1}$ to $c_{j-1}+t$, so $X-F_k=-u_{j-1}$ on the swept interval and (CONTACT (3)) gives
$0\ge -u_{j-1}t\big(J_{k,P}(c_{j-1})+L_Jt\big)-u_{j-1}t\,e_R$; divide by $u_{j-1}t>0$ and use $t\le1/k$, $|J_{k,P}-J|\le e_J$ at the node: $J(c_{j-1})\ge-(L_J/k+e_R+e_J)=-\hat e(k)$. Motion 2 (move $c_j$ left by $t<\min\{1/k,(c_j-c_{j-1})/2,(B_{j-1}-B_j)/(2P_j)\}$, so $X-F_k=+u_j$ on $[c_j-t,c_j)$) gives symmetrically $J(c_j)\le+\hat e(k)$. All other indices cancel exactly in $\mathcal R_{F_k}-\mathcal R_X$ (same price, mass, preceding level, same $P$). This replaces T-5/T-6/T-7 with no limit taken.
**(b)** $(E^2J)'\ge\mu>0$ on $[a-\varepsilon,R_0]$ (certified) and $E^2J$ is continuous there ($N'$ is continuous at $a$ since $E^2N'$ is an integral of $gEf$ with $E>0$; no jump at $1$ per THEOREM.md §1), so $E(c_j)^2J(c_j)-E(c_{j-1})^2J(c_{j-1})\ge\mu(c_j-c_{j-1})$; the left side is $\le E(R_0)^2(\hat e+\hat e)$ by (a) and $E\le E(R_0)$.
**(c)** $\mu>0$ makes $E^2J$ strictly increasing on $[a-\varepsilon,R_0]$, so $J$ has **at most one** zero there and cannot cross from $+$ to $-$; with $J(a-\varepsilon)<0<J(R_0)$ (certified) there is exactly one zero $y_*$ and $J<0$ on $[a-\varepsilon,y_*)$, $J>0$ on $(y_*,R_0]$. If $c_{j-1}\le y_*-\delta$ then $J(c_{j-1})\le-M(\delta)<-\hat e(k)$, contradicting (a); similarly $c_j\ge y_*+\delta$ contradicts $J(c_j)\le\hat e(k)<m(\delta)$.
**(d)** $K'=FJ$ with $F>0$: $K$ strictly decreases on $(a,y_*)$ and strictly increases on $(y_*,1)$; $K<0$ on $(a,1)$ (THEOREM.md §1 item 2, from [POSTING §4](../../../continuous/POSTING.md)). Since $W_\delta\subset(a,1)$ (asserted in the replay), $\max_{W_\delta}K=\max\{K(y_*-\delta),K(y_*+\delta)\}=-\kappa(\delta)<0$, and $c_j\in W_\delta$ by (c). ∎

This is the effective replacement for T-8: instead of "$x=y$ and $J(y)=0$" in a subsequential limit, any drop at level $k$ is **confined to an explicit window** where $K\le-\kappa(\delta)$ uniformly, with an explicit gap bound. The certified constants of §4 make every quantity in (b)–(d) explicit.

---

## 6. Activation vs full result (`[CONDITIONAL]` on I3–I7)

- **Activation threshold** $k_{\rm act}(\delta)$: the smallest $k\ge k_{\rm contact}$ such that the nodes lie in $[a-\varepsilon,R_0]$ and
$$\hat e(k)<\min\{M(\delta),\;m(\delta)\}.$$
For every $k\ge k_{\rm act}(\delta)$, **any** strict profit drop is confined to $W_\delta$ with $K(c_j)\le-\kappa(\delta)$ (Lemma (c)–(d)). The contradiction machinery is *armed*: Motion 3 now only has to beat the explicit constant $\kappa(\delta)$ — it no longer matters where in $[a,R_0]$ the drop sits. Numerically (certified, §4): with $\delta=1/20$ activation needs $\hat e(k)<0.3978$; with $\delta=1/10$, $\hat e(k)<0.6472$; larger $\delta$ relaxes activation but lowers $\kappa(\delta)$.
- **Full-result threshold** $k_1$: the smallest $k\ge k_{\rm act}(\delta)$ such that additionally
$$B_3(k)+E_K(k)<\kappa(\delta)\quad\text{(Motion 3 closes, replacing T-9–T-12)}$$
and the §4 endpoint margins hold with explicit levels (I7): $H F_k(0)-(H-T_k)\ge\eta_0(k)>0$ (strict zero-node drop; the limiting gap is $Hp-(H-1)\approx0.0760$, teamD T3) and $c_1>a_k$. Then for all $k\ge k_1$ the **full** conclusion of THEOREM.md holds: exact equal-revenue staircase with $n=k-1$ positive nodes, $(H-c_i)F_k(c_i)=H-T_k$, and strictly larger zero-node profit.

The two thresholds solve **different** inequalities: activation compares the *localization* errors $\hat e(k)$ against the $O(1)$ constants $M(\delta),m(\delta)$; the full result compares the *Motion-3 budget* $B_3(k)+E_K(k)$ against $\kappa(\delta)$. Always $k_{\rm act}\le k_1$; which input decays slowest determines $k_1$ — per teamD's verdict the CONTACT-chain inputs dominate ($k_{\rm nodrop}\approx k_{\rm contact}$, heuristically $10^6$–$10^8$ sharpened / $\gtrsim10^{11}$ literal; **cited, not re-derived**). Given any future proved bounds on I3–I7 as functions of $k$, this note's inequalities yield an explicit $k_{\rm act}$ and $k_1$ by direct substitution — that substitution is the entire remaining work.

---

## 7. What is not claimed

- No numeric $k_1$, $k_{\rm act}$, or $k_{\rm contact}$ is asserted here; the input levels I3–I7 as explicit functions of $k$ remain open (teamD ledger rows L1–L6, C1–C5).
- The certified constants of §4 concern the **limiting** Bellam object only; they are not finite-$k$ certificates and assert nothing about $k\le8$ (eight-lab) or the diagonal family (general-adjacent labs).
- The lemma is conditional on the uniform prefix estimates (I3–I5) over *all* motion prefixes — the effective replacement for THEOREM.md's "otherwise take a violating subsequence of choices"; proving those uniformities quantitatively is part of the open CONTACT-chain work.
- Nothing here duplicates or modifies the existing thresholds listed in §1.

## Post-audit simplification of §5

For an arbitrarily small admissible step at **fixed** k, I5 can be
omitted entirely. Assume I3 and I4 uniformly for all such steps and
continuity of the limiting J at the two nodes. The [audit](AUDIT.md)
discusses the knots. Let L and R be the left and right node of a strict
drop. For each step use its own comparison prefix. CONTACT (3) and
I4, divided by positive swept mass times step length, imply that
the average of the finite kernel on [L,L+t] is at least −e_R, and on
[R−t,R] at most e_R for the opposite motion. I3 changes each average
by at most e_J. Send t to zero only in the resulting averages of J.
The strict drop and positive spacing permit arbitrarily small steps.
Thus J(L) ≥ −(e_R+e_J) and J(R) ≤ e_R+e_J. No prefix convergence
as t decreases is needed. This permits using e_R+e_J throughout the
localization conclusion. It supplies no rate for either input.
