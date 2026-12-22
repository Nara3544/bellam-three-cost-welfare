# Count-independent scope of the first strict profit drop exclusion

**Question.** Can the eight-cost exclusion of a first strict profit drop
([ORDER_SPLIT](../../wave3/teamB_localization/ORDER_SPLIT.md),
[ORDER_ROWS](../../wave3/teamB_localization/ORDER_ROWS.md), replayed at the
witness cap in [eight-lab/order-split-witness-cap](../../eight-lab/order-split-witness-cap/README.md))
be reused count-independently — for every $k$, or at least at $k=9$ — and
evaluated at the *actual attaining odds* $\kappa_k=\gamma_k/(1-\gamma_k)$
rather than at an odds cap?

**Answer in one paragraph.** The exclusion decomposes into (i) algebraic
adjoint identities, (ii) a global parameter box, (iii) chamber constants, and
(iv) a directed interval cover. Items (i)–(iii) are count-independent given an
odds cap, and the cap itself transfers to every $k\ge9$ exactly (§4, F1).
Item (iv) is **not** reusable: its inverse-survival lower bound `inv7` is a
seven-coordinate water-level bound that is **unsound at $m=8$ positive
hazards** (CE-1) and strictly load-bearing (CE-3), so the cover must be rerun
with an eight-coordinate bound `inv8`, which is strictly weaker; whether it
still passes is an open computation, not asserted here. A statement "at actual
attaining odds" is available at $k=8$ (where $\kappa_8$ is now known to 55
decimals) but **not** at $k=9$, where only the cap
$U_9^{\rm new}/(1-U_9^{\rm new})<K_{\rm w,9}$ exists; exact counterexamples (CE-2) show that no
sub-cap pointwise score bound can exclude first drops, so the attaining
structure is indispensable. Everything below is exact rational arithmetic,
replayed by [replay.py](replay.py); no interval cover was run.

## 1. Where the exclusion sits

In the unrestricted reduction ([ACTIVE_REDUCTION](../../wave3/teamB_localization/ACTIVE_REDUCTION.md)
step 3), an attaining fully active ordered seller with a first strict drop at
rank $j$ must satisfy the pointwise adjoint conditions
$\sum_{i<j}a_iJ_i=0$ (two-sided plateau variation) and $J_j\le0$ (raising
$Y_j$ alone), derived in ORDER_ROWS. ORDER_SPLIT turns these into scalar
inequalities over $(A,r,u,H,P,h,b)$ and the directed cover
`unified-k/eight-lab/order-split-witness-cap/verify_order_split_witness_cap.cpp`
rejects all 30 slices of the box
$A\in[1/8,2]$, $r\in[0,4]$, $u\in[0,1]$, $H\in[0,128]$ (10,169,124 outer
nodes) with the odds initializer $K_+=454362/100000$. This note audits which
inputs of that computation depend on the count $k=8$.

## 2. Threshold parameters

| Parameter | Value | Source / role |
| --- | --- | --- |
| $K_0$ | $204903/45097\approx4.5436060$ | milestone odds cap; **below** actual $\kappa_8$ (replay Part 1b) |
| $U_8/(1-U_8)$ | $\approx4.543614636232934$ | exact eight-cost witness upper odds |
| $K_{\rm w}$ | $45436146362329342/10^{16}$ | witness-cap comparison odds |
| $K_+$ | $454362/100000=4.54362$ | cover odds initializer (witness-cap variant) |
| $568/125$, $91/20$ | $4.544$, $4.55$ | inherited branch caps (ONE_INACTIVE, FIRST_GLOBAL, UNIFORM) |
| $\kappa_8$ | 55-decimal enclosure, $\approx4.54361463623292798871$ | actual eight-cost attaining odds |
| $U_9$ old / new | $817566823906909671/10^{18}$ / $8175668239069014854\ldots3255/10^{70}$ | nine-cost feasible upper witnesses (`unified-k/breaker/witnesses_k8_9_10.json`; `unified-k/nine-lab/local-sharp`) |
| $K_{\rm w,9}$ | $44814591370690667/10^{16}\approx4.481459137069066$ | nine-cost witness odds cap (ordered-candidate) |
| $A$ box | $A\ge1/(K+1)>1/8$, $\exp A-1<K\Rightarrow A<9/5$ | FIRST_GLOBAL; from the cap alone |
| $r$, $u$, $H$ box | $r\in(0,4)$, $u\in[0,1)$, $H\le2\kappa/A<128$ | FIRST_GLOBAL / FIRST_SIGN; from the cap alone |
| $P$ chamber | $.03(1+r)<P<.17(1+r)$ | TOP_FLOOR (lower, $k\ge8$) + SPLIT_JOINT (upper) |
| $h$ chamber | $0<h\le\varepsilon=3/20$ | FULL_ORDER §1 (decline checker, cap $91/20$) |
| SPLIT_JOINT regimes | $(4.55,m{=}8)$ for $k=8,9$; $(4.44,11)$ for $k=10..12$; $(4.36,\infty)$ for $k\ge13$ | `unified-k/wave3/teamB_localization/verify_split_joint.py` |
| cover guards | 30 slices of width $1/16$ in $A$; node guard $1.5\times10^8$; width guard $10^{-6}$ | witness-cap checker |
| $k=9$ diagonal chamber | $9/25\le A\le79/100$, $1/50\le r\le113/500$, $a_i<3/10$, $a_1>A/50$ | `unified-k/nine-lab/ordered-candidate`; strictly inside the cover box (replay Part 1e) |

## 3. Count-dependence inventory

| Input | Count-independent? | Evidence |
| --- | --- | --- |
| ORDER_ROWS identities (row (1), $J_j$ subtraction, suffix flow $e=t-UW$) | **Yes** — pure algebra in $(a,Y,K)$ | exact regression `unified-k/wave3/teamB_localization/verify_order_rows.py` through $m=8$ ($k=9$) at $K=9/2$, 1792 identities; replay Part 3d re-verifies the adjoint core at $m=8$ with a drop via exact dual numbers |
| Global box $(A,r,u,H)$ | **Yes**, given cap $91/20$ | FIRST_GLOBAL derives all bounds from $K\le91/20$ alone |
| FIRST_GLOBAL / TOP_FLOOR / decline checkers | **Yes**, given cap | source inspection: `unified-k/wave3/teamB_localization/verify_first_global.cpp:36`, `verify_top_floor.cpp:36`, `verify_decline.cpp:36` all use `I k=I(91)/20` and the **count-free** bound $1/q\ge\exp(A-u)/(1-u)$; no coordinate-count constants |
| FULL_ORDER §2 slopes (`unified-k/wave3/teamB_localization/verify_wide.py`) | cap $91/20$; uses SPLIT_JOINT $.17$ | regime-dependent through SPLIT_JOINT only |
| SPLIT_JOINT $.17$ prefix cap | **Yes in coverage**, regime-specific constants | regimes $(4.55,8)/(4.44,11)/(4.36,\infty)$; the $m=8$ regime covers $k=9$ (positive costs $\le8$) |
| TOP_FLOOR $.03$, FULL_ORDER $\varepsilon=3/20$ | declared $k\ge8$ scope; checkers count-free given cap | docs + source inspection as above |
| **cover inverse-survival bound `inv7`** | **No — $k=8$-specific** | `unified-k/eight-lab/order-split-witness-cap/verify_order_split_witness_cap.cpp:58,100,190,235`; the cap-transfer audit states it "applies because exactly seven positive ranks remain". Unsound at $m=8$ (CE-1) |
| cover odds initializer $K_+$ | **Yes** — transfers to all $k\ge9$ | exact chain, §4 F1 (replay Part 1) |

## 4. Findings

**F1 (odds-cap transfer lemma, exact).**
$K_0<U_8/(1-U_8)<K_{\rm w}<K_+<568/125<91/20$ with the audited difference
identities reproduced exactly, and for nine costs
$U_9^{\rm new}<U_9^{\rm old}$,
$U_9^{\rm new}/(1-U_9^{\rm new})\approx4.481459137068820<K_{\rm w,9}<K_{\rm w}<K_+$.
The exact witness tree values were recomputed from the pinned rational data
($k=8$: 65 words; $k=9$: 129 words): $\tau_8<U_8$, $K_8^{\rm w}<K_{\rm w}$;
$\tau_9<U_9^{\rm old}$, $K_9^{\rm w}<K_{\rm w,9}$ (gap
$2.986\times10^{-17}$). Since each witness is a feasible instance,
$\gamma_k$ is bounded by its tree value; with the inherited strict decrease
of $\gamma_k$ (`continuous/ADJACENT.md`), **for every $k\ge9$:**
$\kappa_k<U_9^{\rm new}/(1-U_9^{\rm new})<K_{\rm w,9}<K_{\rm w}<K_+<91/20$.
The cover's odds initializer therefore transfers count-independently above
8. (Replay Part 1.) Note $K_0$ does **not** cover the actual $\kappa_8$ —
this is why the witness-cap variant widened the initializer.

**F2 (algebraic core is count-independent).** The ORDER_ROWS adjoint
identities hold at any hazard count; the raw telescoping
$1-S_{\rm raw}=B_k-KL_k$ was verified exactly at $k=9$ ($m=8$) on the
nine-cost witness diagonal, including $S_{\rm raw}=1$ at its own odds
$K_9^{\rm w}$ (extending `unified-k/verify_unified.py` check (b), which stops at
$k=8$), and the dual-number identity
$\partial S_{\rm raw}/\partial Y_j=q\,a_jJ_j$ holds exactly at $m=8$ with a
first strict drop (replay Parts 3a, 3d).

**F3 (box and chamber transfer).** The $k=9$ diagonal candidate chamber lies
strictly inside the cover box and below cap $91/20$ (replay Part 1e), and
SPLIT_JOINT's $(4.55,m{=}8)$ regime covers $k=9$.

**F4 (the blocker).** The cover's `inv7` is a $\le7$-coordinate water-level
lower bound on $1/q=\prod(1-a_i)^{-1}$. At $k=9$ there can be $m=8$ positive
hazards; spreading the same hazard sum over 8 coordinates gives a strictly
smaller $1/q$, so `inv7` **overestimates** the lower bound — it is unsound
(CE-1). The correct `inv8` is strictly weaker (CE-3a) and `inv7` strictly
exceeds the count-free $\exp(A-u)/(1-u)$ bound used in the same `max()`
(CE-3b), so the refinement is load-bearing: every cover rejection that used
`inv7` weakens at $k=9$. Whether the cover still passes with `inv8` is an
open computation (~$10^7$ outer nodes at $k=8$); **no pass or fail is
asserted here**.

**F5 (actual attaining odds).** The scalar variation equations constrain the
actual $\kappa$; the directed implementation replaces $K$ by cap upper
bounds throughout (ORDER_SPLIT: "group terms before replacing $K$ by
$\kappa$"). At $k=8$ the actual $\kappa_8$ is now known (55-decimal
enclosure), so an actual-odds variant — initializing $K$ at the $\kappa_8$
enclosure instead of $K_+$ — is possible and would tighten every
$K$-upper-bound use; it was not run here. At $k=9$ the actual $\kappa_9$ is
unknown (only $\gamma_9<U_9^{\rm new}$), so any $k=9$ exclusion is
necessarily **cap-conditional**; a count-independent exclusion "at actual
attaining odds" is not available at $k=9$ today. CE-2 shows why the
attaining structure cannot be dropped: first-drop profiles with
$S_{\rm raw}>1$ exist at exact in-gap odds below $K_+$.

## 5. Conditional scope for a $k=9$ extension

1. Rerun the order-split cover with `inv8` (and re-audit the source for any
   other count constants; inspection found `inv7` at lines 100, 190, 235 and
   nowhere else in that file). Outcome unknown; a width/node guard failure is
   not a certificate.
2. Confirm the inherited $k\ge8$ document scope covers $k=9$ for
   TERMINAL_GLOBAL, TOP_CONTACT, TAIL_MOTION, EXPOSURE, UNIFORM and the
   inactive branches; the in-tree checkers behind FIRST_GLOBAL, TOP_FLOOR,
   the decline test and `verify_wide.py` were inspected and are count-free
   given the cap, but the remaining inherited engines were not exhaustively
   audited here.
3. SPLIT_JOINT regime $(4.55,8)$ applies at $k=9$ ($m=8$ upper-bounds the
   positive costs).
4. The inactive branches $j=1,2$ remain open at $k=9$
   (`unified-k/nine-lab/README.md`); the first-drop exclusion alone does not finish the
   $k=9$ unrestricted reduction, and the diagonal global minimum at $k=9$
   remains open (`unified-k/nine-lab/k9-exterior` band $0.090<a_8<0.248$).
5. All odds statements are conditional on the inherited strict decrease of
   $\gamma_k$ (`continuous/ADJACENT.md`) and the pinned witness data; they are
   not re-proved here.

## 6. Counterexamples (exact, replay-verified)

- **CE-1 (inv7 unsound at $m=8$).** At $A_0=4/5$ with no floors,
  $\mathrm{inv7}=(35/31)^7=64339296875/27512614111\approx2.338538119839222$,
  while the explicit 8-hazard vector $a_i=1/10$ (sum $4/5$) has
  $1/q=(10/9)^8=100000000/43046721\approx2.323057312541877<\mathrm{inv7}$
  (integer check $10^8\cdot31^7<9^8\cdot35^7$). With floors
  $(A_0,u,b)=(1,1/2,1/4)$: $\mathrm{inv7}\approx3.446281159732843$ vs the
  explicit vector $[1/2,1/4,1/24{\times}6]$ with
  $1/q\approx3.442462091067659<\mathrm{inv7}$. So `inv7` is not a lower bound
  on $1/q$ once 8 positive hazards exist.
- **CE-2 (first-drop profiles inside the certified box, violating below the
  cap).** From the exact nine-cost witness diagonal, lower
  $Y_3{=}\ldots{=}Y_8$ by $1/1000$ (first strict drop at $j=3$). The profile
  lies inside the cover box and the ORDER_SPLIT chamber:
  $A\approx0.51676140\in(1/8,9/5)$, $r\approx0.08788820\in(0,4)$,
  $P=a_1+a_2\approx0.09234860\in(.03(1+r),.17(1+r))$,
  $h\approx0.00108788\le3/20$. At the exact odds
  $K=K_9^{\rm w}+1/100\approx4.491459137069066$ — in-gap
  ($K_9^{\rm w}\ge K_D^{(9)}$ below, $\kappa_8$ enclosure above) and below
  $K_+$ — the exact raw score is $S_{\rm raw}\approx1.002097770132>1$, with
  pointwise adjoints $J_3\approx0.13589037>0$ and
  $\sum_{i<3}a_iJ_i\approx-1.47108862<0$; at $K=K_9^{\rm w}$ the same profile
  has $S_{\rm raw}\approx0.999139755165<1$. Hence (i) $k=9$ first-drop
  configurations populate the very box the $k=8$ cover certifies, so its
  rejection does not transfer (it used $m\le7$ arithmetic, CE-1); and (ii) no
  uniform sub-cap score bound excludes first drops — the attaining
  structure (high equality plus the full perturbation cone at actual odds)
  is indispensable. This violation sits above the witness own odds
  $K_9^{\rm w}$; no violation below $K_9^{\rm w}$ (wave2-style pinch-pair)
  was constructed here.
- **CE-3 (the count-specific refinement is load-bearing).**
  $\mathrm{inv8}<\mathrm{inv7}$ strictly at identical inputs
  ($2.323057312541877<2.338538119839222$ at $A_0=4/5$; floored
  $3.442462091067659<3.446281159732843$), and
  $\mathrm{inv7}(4/5)>\exp_{\rm Taylor10}(4/5)\approx2.225540926187682$, the
  count-free bound in the same `max()` — so replacing `inv7` by `inv8`
  strictly weakens cover tests that currently reject.

## 7. Replay

```sh
python3 -B replay.py        # Python 3.11+ (repo standard 3.12); assertions enabled
```

Standalone: stdlib only, zero floats, zero repo imports; reads the pinned
`unified-k/breaker/witnesses_k8_9_10.json`. Expected: all parts PASS, exit 0
(~5 s), ending with `=== ALL PARTS PASS ===`. The script prints every exact
value quoted above.

## 8. Scope and limitations

Exact rational point checks only. No directed interval cover was run; nothing
here asserts that the $k=8$ order-split cover passes or fails at $k=9$, that
$\gamma_9$ equals any value, or that the unrestricted $k=9$ reduction is
complete. Inherited theorems (strict decrease of $\gamma_k$, attainment,
diagonal telescoping, the $k=8$ branch exclusions) are cited, not re-proved.
This is a computer-assisted analysis note, not an end-to-end formal
certificate.
