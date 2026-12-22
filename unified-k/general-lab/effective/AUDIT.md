# Adversarial audit: unified-k/general-lab/effective vs continuous/rate/THEOREM.md

**Scope.** Adversarial re-examination of [README.md](README.md) and
[verify_effective_localization.py](verify_effective_localization.py) against
[continuous/rate/THEOREM.md](../../../continuous/rate/THEOREM.md), covering: domains at
knots, inequality directions, decimal rounding, both window endpoints, Motion 3, and
whether input **I5** (finite-$k$ Lipschitz level $L_J(k)$) can be replaced by limiting-$J$
oscillation. Prior replay re-run and passes (`ALL CERTIFICATIONS PASSED`).

**Scripts.** [audit_knots.py](audit_knots.py) (knots/anchors/coverage/decimals/directions;
pure stdlib, re-executes the verifier and reuses its integer interval arithmetic) and
[audit_i5.py](audit_i5.py) (certifies the limiting Lipschitz constant $\Lambda$ and the I5
replacement). Both run clean. No git operations, no delegation.

**Verdict.** The certified constants and the lemma/§6 logic are **sound in substance**:
every decision margin is met with wide slack, all inequality directions check out, and the
I5 replacement is **proved** (§4 below). The findings are (i) three README decimal quotes
that are **anti-conservative truncations** — false as stated in the last digit; (ii) one
sign typo in a README §5(a) display (conclusion unaffected); (iii) several **unasserted but
provable** domain conditions at the grid knots (anchor at $t=b$, knot slivers) whose impact
is quantified and negligible ($\lesssim 10^{-9}$ vs margins $\ge 0.139$); (iv) one
definitional gap in I6 (Motion-3 uniformity). None invalidates a certified number.

---

## 1. Domains at knots — findings [F1]–[F3] (audit_knots.py)

The verifier integrates on a $t$-grid $[B_0, H_0] \supset [b, h]$ (prices $[a,1]$) with
three formula regimes: flat $[\ell, a]$ (`seg_la`), middle $[a,1]$ (`seg_a1_cell`,
$t$-cells), top $[1, R_0]$ (`seg_1R0`). The knots are $t=b$ (price $a$) and $t=h$
(price $1$).

- **[F1] K-anchor condition unasserted.** The potential recursion anchors
  `Kpoint[1] = Kcell[0] = I(0,dw[0])*Jcell[0]`, valid only if $b \in [\text{taus}[0],
  \text{taus}[1]]$. The left half is by construction ($B_0 = \lfloor B.l/Q_{12}\rfloor Q_{12}
  \le B.l \le b$); the right half $b \le \text{taus}[1]$ appears **nowhere** as an assert.
  It holds with margin $\text{taus}[1]-B.h = 3.578\times10^{-5}$ (one full cell width
  $dw[0]$), provable from $dw[0] > \mathrm{width}(B) + Q_{12}$ ($9.8\times10^{-15}$ and
  $10^{-12}$ resp.). Same condition underlies the `J(a) < 0` assert (`Jcell[0]` must
  enclose $J$ at price $a$) and the lower end of the $y_*$ bracket. **Impact if it failed:**
  anchor error $\le |J(a)|\cdot(B.h-B_0)\cdot d/L \approx 13.6 \times 10^{-14} \approx
  10^{-12}$, negligible vs $\kappa \ge 0.139$ — but the certificate should assert it.
- **[F2] Knot slivers outside the middle-formula domain.** Cell 0 extends below $b$ by
  $B.h - B_0 = 9.8\times10^{-15}$ (in $t$); cell `i_top` extends above $h$ by
  $\text{taus}[i_{top}+1]-HH.h = 9.0\times10^{-13}$ — because $i_{top} = 15999$ is the
  **last** cell ($H_0 - HH.h < Q_{12} \ll dw$, so $h$ always lands in the last cell;
  provable, unasserted). On these slivers the closed forms $W, Z, K_t, N, P', J$ are not
  enclosures of the true functions (e.g. true $W \equiv 1$ above $h$; the closed form
  grows like $e^{t-h}$). Measured impact: $\le |J'|\cdot 10^{-12} \lesssim 3\times10^{-10}$
  in $J$ (using certified $\Lambda \le 297$, §4), vs decision margins $\ge 0.139$. All uses
  of the affected enclosures (`Jcell[0]`, `Jcell[i_top]`, `Kcell[i_top]`) are additionally
  protected by min/max structures that stay conservative under widening, and by coverage
  from the correct branch at the same points. **Benign in this replay; unasserted in
  general.** Recommend asserts: `B.h <= taus[1]`, `taus[i_top+1] - HH.h <= Q12`,
  `B.h - taus[0] <= Q12 + width(B)`.
- **[F3] Flat formulas applied above $a_{true}$.** `maxJ_over`/`minJ_over`/the $\mu$-loop
  evaluate `seg_la` on `rcells(..., A.h)`, i.e. on $(a_{true}, A.h]$ where $F$ is not flat.
  Width $A.h - A.l = 10^{-21}$; every such point is also covered by a correct branch, and
  the min/max structures make wrong-formula values conservative. Harmless; unasserted.

Grid coverage of $[a-\varepsilon, R_0]$ by correct formulas was verified complete for all
actual calls (`maxJ_over`, `minJ_over`, `maxK_over`, $\mu$-loop): flat branch covers
$[A.l-\varepsilon, A.h]$, middle cells cover $[r_{of\_t}(B_0), r_{of\_t}(\text{taus}[i_{top}+1])]
\supset [a,1]$, top branch covers $[1, R_0.h]$; `cells_overlapping` selects by enclosure
ends (`ta.l`, `tb.h`), which is conservative.

## 2. Directions — verified correct, one display typo [F6]

- **Motions 1/2 (README §5(a)).** Motion 1 ($X-F_k = -u_{j-1}$ on $[c_{j-1}, c_{j-1}+t)$)
  yields $J(c_{j-1}) \ge -\hat e(k)$; Motion 2 ($X-F_k = +u_j$ on $[c_j-t, c_j)$) yields
  $J(c_j) \le +\hat e(k)$. Both directions re-derived and correct; the exact cancellation
  of unmoved indices in $\mathcal R_{F_k} - \mathcal R_X$ (same price, mass, preceding
  level, same $P$; cutoff formula preserved because the profit ordering is preserved) checks
  out, as do the $t$-ranges ($P_{j-1}$ vs $P_j$ in the two motions, matching THEOREM.md §2).
- **[F6] Sign typo in the §5(a) display.** The README displays
  $0 \ge -u_{j-1}t\big(J_{k,P}(c_{j-1}) \mathbf{-} L_J t\big) - u_{j-1}t\,e_R$.
  The valid chain is $\int_c^{c+t} J_{k,P} \le tJ_{k,P}(c) + L_Jt^2$ (Lipschitz from
  above), giving $0 \ge -u_{j-1}t\big(J_{k,P}(c_{j-1}) \mathbf{+} L_J t\big) - u_{j-1}t\,e_R$
  and then $J(c_{j-1}) \ge -(L_J/k + e_R + e_J)$. The typo'd display would imply the
  stronger, unjustified $J(c_{j-1}) \ge L_Jt - e_R - e_J$. **The stated conclusion
  $J(c_{j-1}) \ge -\hat e(k)$ is correct** — it is exactly what the corrected display
  gives — so this is a documentation error, not a mathematical one.
- **Lemma (b)–(d).** Gap bound: $E^2J$ absolutely continuous with $(E^2J)' \ge \mu$ a.e.
  gives $\mu(c_j - c_{j-1}) \le E(c_j)^2J(c_j) - E(c_{j-1})^2J(c_{j-1}) \le 2E(R_0)^2\hat e$
  (case split on signs of $J(c_j), J(c_{j-1})$ verified); direction correct, and
  `gap_hi = ceil(ER0_hi²/mu_lo)` is outward. Window (c): $c_{j-1} \le y_*-\delta \Rightarrow
  J(c_{j-1}) \le -M(\delta) < -\hat e$ (needs $c_{j-1} \ge a-\varepsilon$, hypothesis (i));
  $c_j \ge y_*+\delta \Rightarrow J(c_j) \ge m(\delta) > \hat e$ (needs $c_j \le R_0$);
  with $c_{j-1} < c_j$ this forces **both** nodes into $(y_*-\delta, y_*+\delta)$ — the
  both-endpoints logic is complete. Potential (d): $K' = FJ$ with $F>0$ on $(a,1)$, $J<0$
  on $(a,y_*)$, $J>0$ on $(y_*,1)$ (single zero from $(E^2J)'\ge\mu>0$, $J(a-\varepsilon)<0<J(R_0)$),
  so $\max_{W_\delta} K$ is at an endpoint and $K(c_j) \le -\kappa(\delta)$; $W_\delta
  \subset (a,1)$ is asserted at **both** ends (`y_lo - d > A.h`, `y_hi + d < SCALE`).
- **Verifier constant directions** (audit_knots.py [F6]): $M_{lo} = -\max J$ uses upper
  (`.h`) ends — demonstrated that the wrong end would give $15.046$ instead of $0.665$, an
  invalid "lower bound"; $m_{lo}$ uses `.l`; $\kappa_{lo} = -\max K$ uses `.h`; the
  activation test $e < M_{lo} \wedge e < m_{lo}$ is sufficient since $M_{lo} \le M(\delta)$,
  $m_{lo} \le m(\delta)$. The enlarged-window computations are conservative at **both**
  ends: $M$ over $[A.l-\varepsilon, y_{hi}-\delta] \supseteq [a-\varepsilon, y_*-\delta]$;
  $m$ over $[y_{lo}+\delta, R_0.h] \supseteq [y_*+\delta, R_0]$; $\kappa$ over
  $[y_{lo}-\delta, y_{hi}+\delta] \supseteq W_\delta$.
- **Formula checks.** `seg_la`, `seg_a1_cell`, `seg_1R0` re-derived against POSTING §1/§4
  eq. (4),(7) and THEOREM.md §1 (extension above 1: $F=1$, $w=H-s$, $Y=0$,
  $D=\lambda Q([0,1])$, $N''=-2N'/E$, $(E^2J)' = 2E(N+D+EN')$): all match, including
  $J$ continuous at $a$ and at $1$ (verified numerically: enclosures overlap at both knots)
  and $N'$ continuous at $a$ ($(E^2N')' = \gamma Ef$). The closed forms $W, Z, U, K_t, N,
  P', P(h)$ match NUMERIC.md §1 term by term. `decimal_iv` reproduces the FAMILY.md strict
  bounds as closed intervals (conservative).

## 3. Decimals rounding — finding [F4]: three README quotes are anti-conservative

`fmt(t)` prints the **truncation** of the 50-digit tick expansion to 12 fractional digits
(toward zero). For lower-bound claims this is conservative (printed $\le$ certified), but
for upper bounds and negative endpoints it is **anti-conservative**. Certified ticks vs
README §4 quotes (audit_knots.py [F4] prints full expansions):

| Quantity | README quote | Certified tick | Status |
|---|---|---|---|
| $\mu$ | $\ge 0.260847818776$ | $0.26084781877687\ldots$ | OK (conservative) |
| $M, m, \kappa$ (all $\delta$) | $\ge$ quoted | quoted $\le$ tick | OK (conservative) |
| $E(R_0)$ | $\le 1.644222241332$ | $1.64422224133232\ldots$ | **NOT certified** (quote < tick) |
| gap coeff. $E(R_0)^2/\mu$ | $\le 10.364153288950$ | $10.36415328895021\ldots$ | **NOT certified** |
| $y_*$ upper end | $\le 0.357078953353$ | $0.35707895335323\ldots$ | **NOT certified** (bracket as quoted may exclude $y_*$) |
| $y_*$ lower end | $0.356574302369$ | $0.35657430236961\ldots$ | OK (truncation widens bracket left) |
| $K(1)$ printout | $[-0.001147177605,\,0.001634027174]$ | $[-0.00114717760578\ldots,\,0.00163402717460\ldots]$ | printout narrower than certified; README's manual $[-0.00115, 0.00163]$ is outward and OK |

Impact: negligible for the logic (relative error $\sim 10^{-13}$ on the gap coefficient;
the $y_*$ bracket width $5\times10^{-4}$ dwarfs the $2\times10^{-13}$ truncation), but the
README claims "certified constants replayed exactly" — these three quotes are not outward
roundings. Fix: round upper ends up and lower ends down at the printed precision (e.g.
$E(R_0) \le 1.644222241333$, gap $\le 10.364153288951$, $y_* \in [0.356574302369,
0.357078953354]$), or print more digits.

**[F5]** The verifier docstring/README claim "no floating point anywhere" is inaccurate:
line 431 uses `e_num/100` (float) in display code. All comparisons use integer ticks
(`e = SCALE*e_num//100`), so certified values are unaffected.

## 4. I5 replacement — PROVED (audit_i5.py)

**Claim.** Input I5 ($L_J(k)$, a Lipschitz constant of the finite-$k$ $J_{k,P}$ uniformly
over motion prefixes — an unproved `[INPUT]`) can be **eliminated** from
$\hat e(k)$. Replace it by $\Lambda = \sup_{[a-\varepsilon,R_0]} |J'|$ for the **limiting**
$J$, a certified constant: new $\hat e(k) = \Lambda/k + e_J(k) + e_R(k)$.

**Proof.** $J$ is continuous on $[a-\varepsilon, R_0]$ (knots $a$, $1$ verified: enclosure
overlap in audit_knots.py; analytically $N'$ continuous at $a$, no jump at $1$) and
$|J'| \le \Lambda$ a.e. on each of the three segments, so $J$ is $\Lambda$-Lipschitz there.
Motion 1, with $c = c_{j-1}$, swept interval $[c, c+t] \subset [a-\varepsilon, R_0]$
(hypothesis (i) + $t < (c_j-c_{j-1})/2$):
$$0 \ge \int (X-F_k)J_{k,P} + \mathcal R_{F_k} - \mathcal R_X
= -u\!\int_c^{c+t}\! J_{k,P} + (\mathcal R_{F_k}-\mathcal R_X)
\ge -u\!\int_c^{c+t}\! J_{k,P} - ute_R \quad(\text{I4}),$$
so $\int_c^{c+t} J_{k,P} \ge -te_R$. Also
$$\int_c^{c+t} J_{k,P} = \int_c^{c+t} J + \int_c^{c+t}(J_{k,P}-J)
\le t\max_{[c,c+t]} J + t\,e_J \le t\big(J(c) + \Lambda t\big) + t\,e_J \quad(\text{I3 + $\Lambda$-Lipschitz}).$$
Chaining: $J(c) \ge -(\Lambda t + e_J + e_R) \ge -(\Lambda/k + e_J + e_R)$ using $t \le 1/k$.
Motion 2 is symmetric ($\int_{c_j-t}^{c_j} J_{k,P} \le te_R$ and
$\int J_{k,P} \ge t(J(c_j) - \Lambda t) - te_J$), giving $J(c_j) \le +(\Lambda/k + e_J + e_R)$.
$\square$

I3 and I4 are each used exactly once, exactly as in the README's own derivation — the
replacement costs nothing in form; lemmas (a)–(d) and §6 are unchanged with
$\hat e(k) := \Lambda/k + e_J(k) + e_R(k)$. I5 appears **only** in §5(a) (via $\hat e$), so
the elimination is complete. Note the same trick bounds any residual finite-$k$ oscillation:
$\mathrm{osc}_\tau(J_{k,P}) \le \Lambda\tau + 2e_J$.

**Certification** (audit_i5.py, exact integer interval arithmetic, two independent routes):
- Route 1 reuses the verifier's own certified enclosures:
  $J' = \big((E^2J)' - 2EFJ\big)/E^2$ per segment ($F = p$ flat, $F = L/d$ middle, $F=1$
  top) — consistent with the certified $\mu$ machinery.
- Route 2 uses independently derived closed forms
  (flat: $J' = 2W_bN_{pl} + 2w\lambda m/(p r^3)$; middle:
  $dJ/dr = (P' - (ZK)')/d$ with $Z' = s - W(1+t)$, $K' = -g/t^2 - U/t^2 - 2(U-g)/t^3$;
  top: $J' = 2C_1/E^2 + 2wC_1/E^3$), cross-checked against float finite differences
  (rel. diff $\le 1.2\times10^{-8}$, heuristic display only) and against teamD's
  independent heuristic $\max_{[a,1]}|J'| = 248.49$ at $a+$ — certified
  $J'(a+) \in [248.490692205151, 248.490692205151]$, exact agreement.

$$\boxed{\Lambda \le 296.898431075611 \text{ (route 2)} \quad [\text{route 1: } 297.015878765456]}$$

dominated by the flat segment near $a-\varepsilon$ ($J'(a-) = 265.056\ldots$, growing as
$r \downarrow$); middle sup $248.55$ (at $a+$); top sup $1.81$. One-sided knot derivatives:
$J'(a-) = 265.056$, $J'(a+) = 248.491$, $J'(1-) = -0.434$, $J'(1+) = 1.802$ — $J'$ jumps at
both knots (as expected, $f$ jumps), $J$ itself continuous, so the Lipschitz conclusion
across knots is valid.

## 5. Motion 3 — verified, one definitional gap [F8]

- THEOREM.md §3 re-checked algebraically: heights $P_i \mapsto (1-t)P_i$ ($i<j$) give
  masses $\tilde u_i = (1-t)u_i$ ($i<j$), $\tilde u_j = u_j + tP_{j-1}$, $\tilde u_i = u_i$
  ($i>j$); $X - F_k = -tF_k$ on $[0, c_j)$; $\tilde\beta_j = (\beta_j+t)/(1-t)$,
  $|\tilde\beta_j - \beta_j| = t(1+\beta_j)/(1-t)$; early profits scale by $1-t$ (ties
  preserved), the drop stays strict for $t < (B_{j-1}-B_j)/B_{j-1}$. The correction
  bounds $Ct\sum_{i<j}u_i\beta_i$ and $C\{t(\beta_j+t) + u_jt\}$ check out (using
  $P_{j-1} \le 1$, $1/(1-t) \le 2$ for $t<1/2$). Direction: $0 \ge -t\int_0^{c_j}F_kJ_{k,P}
  + o(t)$ gives $K(c_j) \ge -(B_3(k)+E_K(k))$ effectively, contradicting lemma (d)
  $K(c_j) \le -\kappa(\delta)$ iff $B_3(k)+E_K(k) < \kappa(\delta)$ — matches README §6.
  The README's I4 instance $e_R = (1+b_k)H[\mathrm{Lip}(P)\alpha_k + (2+\alpha_k)\|P'\|_\infty]$
  re-derived from the $\partial_x T_P$ display: correct.
- **[F8] Definitional gap in I6.** $E_K(k) \ge |\int_0^{c_j}F_kJ_{k,P} - K(c_j)|$ and the
  budget $B_3(k)$ are stated without an explicit **sup over the Motion-3 prefix family**
  $\{P_t\}$ (all $t$ in the explicit range). Motion 3's inequality is derived per fixed $t$
  with the rescaled alternative's own prefix $P_t$; THEOREM.md §3 itself invokes "the
  uniform estimates in CONTACT §2 for every such choice of $t$" — a nonconstructive step
  that the effective note must convert into an explicit supremum, as it correctly does for
  $e_J$ in I3 ("sup over all comparison prefixes arising in Motions 1–3") but not for
  $B_3, E_K$ in I6. Easily fixed by adding "uniformly over all Motion-3 prefixes $P_t$"
  to I6; does not affect any certified constant.

## 6. Objections summary

1. **[F4]** Three README §4 upper-bound quotes ($E(R_0)$, gap coefficient, $y_*$ upper end)
   are truncations, not outward roundings — false as stated in the last digit(s). Fix
   `fmt` usage or the quotes.
2. **[F6]** Sign typo in the README §5(a) Motion-1 display ($-L_Jt$ should be $+L_Jt$);
   conclusion unaffected.
3. **[F1–F3]** Unasserted (but provable, and holding with wide margin in this replay)
   domain conditions: K-anchor $b \le \text{taus}[1]$; knot slivers $\le Q_{12}$; flat
   formulas on $(a_{true}, A.h]$. Recommend adding the asserts listed in §1. Impact
   quantified $\lesssim 10^{-9}$, negligible vs margins $\ge 0.139$.
4. **[F8]** I6 should state the sup over Motion-3 prefixes explicitly for $B_3(k)$ and
   $E_K(k)$.
5. **[F5]** "No floating point anywhere" is inaccurate (display-only float at line 431).
6. **I5 replacement (positive result).** Proved and certified: $\hat e(k) =
   \Lambda/k + e_J(k) + e_R(k)$ with $\Lambda \le 296.898431075611$ eliminates the unproved
   finite-$k$ input I5 at zero cost. This removes one conditional input from the
   activation/full-result chain; the remaining `[INPUT]`s are I3 ($e_J$), I4 ($e_R$),
   I6 ($B_3, E_K$, now with the F8 caveat), I7 (endpoint levels), and $k_{\rm contact}$.

**What was NOT found:** no error in any certified constant's value, no direction error in
the lemma or §6 inequalities, no gap in the both-endpoints window logic, no Motion-3 sign
error, no mis-derivation of the segment formulas, and no inconsistency with the independent
teamD heuristics ($y_* \approx 0.35683$ inside the certified bracket; $J'(a+) = 248.49$
matched exactly; $K(1) \approx 0$ within the certified enclosure).
