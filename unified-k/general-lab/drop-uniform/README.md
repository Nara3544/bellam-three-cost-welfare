> **Update.** [Complete records and replay](COMPLETE.md) cover all 30 slices. The timeout discussion below describes the initial run.

# Count-free first-drop cover at cap 448146/100000 (water-level bound removed)

**Question.** Can the directed order-split cover of
[eight-lab/order-split-witness-cap](../../eight-lab/order-split-witness-cap/README.md)
be made count-independent by removing the seven-coordinate water-level bound
`inv7` **entirely** — retaining only the count-free exponential lower bounds on
$1/q$ — while tightening the odds initializer from
$K_+=454362/100000$ to $448146/100000$, just above the nine-cost witness cap
$K_{\rm w,9}$? This note follows
[general-lab/drop](../drop/README.md), which identified `inv7` as the sole
count-dependent input (its F4) and left the rerun open.

**Answer in one paragraph.** Yes — with a compute caveat. Every cap use in
the source is an upper-bound use (§2), so tightening
$K_+\to448146/100000$ preserves the soundness of all tests wherever the new
cap still upper-bounds the true odds — which it does for every $k\ge9$
(§5), but not for $k=8$. With `inv7` removed, every $1/q$ lower bound is
count-free (§3). The cover was run single-core on all 30 slices and
**closes: 30/30 PASS, 9,473,002 outer nodes** (§4). The hard middle slices
need large wall budgets (slice 9: 849–2153 s depending on machine
contention; node counts are deterministic and were reproduced exactly by an
independent run), so short-budget attempts time out — a timeout is not a
certificate in either direction. Diagnostics (§6) show count-aware
water-level variants close the same band several times faster at the
tightened cap, but the count-free exp-only variant closes every slice given
sufficient budget. The remaining conditions are scope conditions, not
coverage gaps (§5, §6).

## 1. Source changes (exact)

[verify_order_split_drop_uniform.cpp](verify_order_split_drop_uniform.cpp)
is byte-identical to
`eight-lab/order-split-witness-cap/verify_order_split_witness_cap.cpp`
except for six edits (verified by `diff`; SHA-256
`a3b3b14556ee66da3d5c3b4a656a6efd78907c9ff17adfc16aaee580dcd5e97f`):

| # | Original | This variant |
| --- | --- | --- |
| 1 | header comment (eight-cost, $K_+$) | header comment (count-free, $448146/100000$) |
| 2 | `powp` helper + `inv7` definition (divisors/powers $7,6,5$) | removed entirely (`powp` had no other caller) |
| 3 | `t=max(exp1(A.l-u.l)/(1-u.l), inv7(A,u.l))` | `t=exp1(A.l-u.l)/(1-u.l)` (line 87) |
| 4 | `inv=max(exp1(A-u.l-b)/((1-u.l)(1-b)), inv7(A,u.l,b.l))` | `inv=` exponential term only (line 177) |
| 5 | `invB=max(exp1(A-u.l-B.l)/((1-u.l)(1-B.l)), inv7(A,u.l,B.l))` | `invB=` exponential term only (line 222) |
| 6 | cap initializer `I(454362)/100000` | `I(448146)/100000` (line 87) |

No other line changed: all interval arithmetic, logarithm certificates,
chamber constants, cover protocol, guards and slice geometry are untouched.

## 2. Cap-direction audit

**Principle.** Every test in the cover is sound for any initializer $k$ with
$K\le k$, where $K=\kappa$ is the true attaining odds, **iff** $k$ is only
ever used as an *upper* bound on $K$. Tightening $K_+\to448146/100000$ then
preserves soundness wherever $448146/100000$ still upper-bounds $K$; individual
tests get stronger or weaker, which is empirical (§4).

**Result.** All 24 syntactic uses of the cap variable `k` in `test`, `prefix`,
`decline` and `hazard` are upper-bound uses; none requires $k\le K$:

| Line | Use | Direction required | Sound under tightening? |
| --- | --- | --- | --- |
| 89 | `d.l>=(k*r).h` | $K r\le k r$ (test $\delta<Kr$) | yes, stronger |
| 93, 118 | `kl.l>k.h` | $kl\le K\le k$ since $kl=(c{+}dH)/g\le(C{+}{\delta}H)/G=K$ | yes, stronger |
| 94 | `G=((c+d*H)/k).l` | $k$ upper in denominator, numerator $\ge0$: lower bound on $G_{\rm true}=(C+{\delta}H)/K$ | yes |
| 96 | `(k*g-c)/H.l` | ${\delta}H=KG-C\le k g-c$ | yes, stronger |
| 99 | `th=(k*g+(1+r+A)*H)/((1+r)(1+H))` | $C(1{+}H)=KG+(1{+}r{+}a)H\le k g+(1{+}r{+}A)H$; `th` upper-bounds $1/q$ | yes, stronger |
| 100 | `dh=min((k*r).h,(k*g-1-r-al)/(1+H))` | $\delta<Kr\le kr$; $\delta=(KG-1-r-a)/(1+H)$ | yes, stronger |
| 104 | `dh≤(k(1+eu)-R t(1+H)/(1-u))/(R/r²+eu/R)` | from FIRST_GLOBAL (3): $\delta\le N(e)/D(e)$ with $N=K(1{+}e)-RT/(1{-}u)$, $D=R/r^2+e/R$; $N/D$ strictly increasing in $e$ (derivative numerator $K(R^2-r^2)/(Rr^2)+T/(1-u)>0$), so $\delta\le N(e_u)/D(e_u)$; $k$ upper in numerator, $t\le1/q$ | yes, stronger |
| 108 | test `...-k*(1+eu)).l>0` | paired with the line-104 bound; $k$ upper | yes, stronger |
| 119 | `al≥c/(k+1)` | $k$ upper in denominator, $c\ge0$ | yes |
| 121 | `dn≥d/k` | $k$ upper in denominator, $d\ge0$: lower bound on $\delta/K$ | yes, stronger |
| 122 | `du≤(1+eu-R t(1+H)/(1-u)/k)/(...)` | $t/k$ lower-bounds $1/(qK)$, subtracted | yes, stronger |
| 123 | `Z=(1+H)max((c/k).l,((1+r+al)/k+dn).l)` | $k$ upper in denominators, numerators $\ge0$ | yes, stronger |
| 145 | `B=(H+c/A)/k` | lower bound on $(H+C/A)/K$; $k$ upper in denominator | yes |
| 155, 183 | tests `...-k*g).l>0`, `...-k*gg).l>0` | $k g$ upper-bounds $KG$ | yes, stronger |
| 184 | `zz=(1+H)max((cc/k).l,...)` | $k$ upper in denominators | yes |
| 190, 199, 220 | `required/req/req1=...+(ch(1+H)/(1-b)-yH)/k` | grouped numerator positive (ORDER_SPLIT: "group terms before replacing $K$ by $\kappa$"), so $/k$ lower-bounds $/K$ | yes |
| 206 | test `V*(H+cc/A)/k+...>1` | $(H+cc/A)/k$ lower-bounds $(H+C/A)/K$ | yes |
| 225 | `dn1≥(ca-1-r-A)/k` | binds only when positive (max with `dn.l`); then $k$ upper in denominator | yes |
| 226 | test `ca/k+dn1*H-gd>0` | $ca/k$ lower-bounds $C/K$; true LHS $=G\le g$ | yes, stronger |

The chamber constants are **not** keyed to the cover cap: $.03(1+r)<P$ is
TOP_FLOOR (checker at cap $91/20$, count-free), $h\le3/20$ is FULL_ORDER §1
(same), and $P<.17(1+r)$ is SPLIT_JOINT, whose regimes $(4.55,8)$,
$(4.44,11)$, $(4.36,\infty)$ are certified against the **true** per-$k$ odds
(via the 10- and 13-cost diagonal witnesses plus strict decrease), all below
$448146/100000$ for $k\ge9$ — see §5.

## 3. Count-assumption audit

**`inv7` was the only count-dependent construct.** `grep` confirms the
definition and exactly three call sites (original lines 58, 100, 190, 235) and
no other coordinate-count constant anywhere in the file. All remaining
literals are count-free: `exp1` Taylor degree 10, atanh degree 23 with tail
$2^{-42}$, frexp exponent guard $\le28$, chamber constants $3/100$, $17/100$,
$3/20$, slice geometry $30\times1/16$, node guard $1.5\times10^8$, width guard
$10^{-6}$, subdivision weights, and the fixed refinement-loop counts
(4/4/4/3), which are iteration counts, not hazard counts.

**The retained exponential bounds are count-free and sound at any hazard
count $m\ge1$:**

- One floor (`t`, line 87): $1/q=\prod_i(1-a_i)^{-1}\ge
  \exp(A-a_1)/(1-a_1)$, and $f(a_1)=\exp(A-a_1)/(1-a_1)$ is increasing in
  $a_1$ (derivative $\exp(A-a_1)\,a_1/(1-a_1)^2\ge0$), so the lower endpoints
  $A.l$, $u.l$ give a valid lower bound. No coordinate count enters.
- Two floors (`inv`, `invB`): same argument with two distinct floored
  coordinates $a_1\ge u.l$ and $a_j\ge b.l$ (resp. $B.l$). Distinctness holds
  because $j\ge2$: the chamber has $P=\sum_{i<j}a_i\ge.03(1+r)>0$. At
  $k\ge9$ there are $m\ge8$ positive ranks, so both floors always exist.

Exact rational mirrors (replay Part 3) verify on the CE-1 vectors of
[drop](../drop/README.md) §6 that the exponential bounds are sound lower
bounds on $1/q$ at $m=8$ where `inv7` was not, and that `inv7` strictly
exceeded them (CE-3b): the removal **weakens** every test that used `inv7`.

## 4. Run record

Full record in [TRANSCRIPT.md](TRANSCRIPT.md). Machine: Apple M5 (arm64),
`g++` = Apple clang 21.0.0, flags `-std=c++17 -O3 -fno-fast-math
-ffp-contract=off`; the binary self-checks IEEE binary64, round-to-nearest,
gradual underflow, `FLT_EVAL_METHOD==0` and the bit layout at startup.
**Single core**: exactly one slice process at a time, one slice number per
process, no parallel jobs.

- **All 30 slices PASS**, total 9,473,002 outer nodes. A verification pass
  with the final binary reproduced every count exactly, and slices 9–10 were
  re-run first-hand (PASS 9 400573 in 848.5 s; PASS 10 274363 in 568.7 s).
- **Wall-time caveat.** The hard band needs large budgets: slice 7 PASS
  170335 (213.3 s), slice 8 PASS 267115 (667.4 s), slice 9 PASS 400573
  (848.5 s here; 2153 s in a contended independent run), slice 10 PASS
  274363 (568.7 s here; 1091 s contended). Earlier attempts with 120–900 s
  budgets timed out on slices 7–10; those were budget limits, not guard
  trips — node counts are deterministic and an independent reproduction
  (`../original-split/reproductions/results.log`, same source SHA-256)
  matched every overlapping count exactly.
- For comparison, the witness-cap cover (`inv7` + $K_+$) passed all 30
  slices with 10,169,124 outer nodes; the count-free variant needs a
  comparable total (9,473,002) but concentrated in the middle band, where
  the removed water-level bound used to do the work.

## 5. Conditional scope

1. **Odds cap.** For every $k\ge9$:
   $\kappa_k<U_9^{\rm new}/(1-U_9^{\rm new})<K_{\rm w,9}<448146/100000<K_+<568/125<91/20$
   (exact gap $448146/100000-K_{\rm w,9}=8629309333/10^{16}>0$; replay Part 2),
   conditional on the pinned nine-cost witness $U_9^{\rm new}$ and the
   inherited strict decrease of $\gamma_k$ (`continuous/ADJACENT.md`), which
   are cited, not re-proved here.
2. **$k=8$ is out of scope.** The 55-decimal enclosure of $\kappa_8$
   ($\approx4.5436146$) lies strictly **above** $448146/100000$; this variant
   certifies nothing at $k=8$ (the witness-cap cover at $K_+$ remains the
   $k=8$ certificate).
3. **Chamber constants at $k\ge9$.** TOP_FLOOR $.03$ and FULL_ORDER
   $\varepsilon=3/20$ are certified at cap $91/20$ (count-free checkers), which
   upper-bounds every true $\kappa_k$, $k\ge9$. SPLIT_JOINT $.17$ applies per
   regime against true odds: $(4.55,8)$ at $k=9$ ($\kappa_9<4.48146<4.55$);
   $(4.44,11)$ at $k=10..12$ ($\kappa_k\le\kappa_{10}<U_{10}/(1-U_{10})\approx4.4328<4.44$,
   replay Part 2d); $(4.36,\infty)$ at $k\ge13$ (13-cost witness, inherited).
4. **Box containment.** Under the new cap: $A\ge1/(K+1)>1/8$
   ($1/5.48146\approx0.1824$), $A<\ln(1+K)<2$, $H\le2K/A<128$, $r<4$
   inherited from $K\le91/20$ (a weaker hypothesis); the 30-slice box
   $[1/8,2]\times[0,4]\times[0,1]\times[0,128]$ still contains every feasible
   point (replay Part 2e).
5. **Count-freedom.** With `inv7` removed, every $1/q$ lower bound in the
   source is valid at any positive-hazard count (§3), so the cover's
   arithmetic is sound for all $k\ge9$ simultaneously — and the cover does
   close (§4, §6.1).
6. The first-drop exclusion alone does not finish the $k=9$ unrestricted
   reduction: the inactive branches $j=1,2$ and the diagonal global minimum
   at $k=9$ remain open as stated in [drop](../drop/README.md) §5.

## 6. Blockers and residual conditions (precise)

1. **Coverage: resolved.** All 30 slices PASS (§4); no missing slices. The
   earlier timeout diagnosis was budget-limited: wall time in the hard band
   is contention-sensitive while node counts are deterministic, and every
   slice eventually returned PASS. Residual practical caveat: a rerun needs
   budgets of order 10³ s per hard slice (7–10), not the 120 s used in the
   first attempts.
2. **Cost of count-freedom, quantified by diagnostics** (120 s budgets,
   slices 7 and 10; diagnostic binaries built in /tmp from read-only
   sources, not archived):

   | Variant | slice 7 | slice 10 |
   | --- | --- | --- |
   | `inv8` + cap 448146/100000 (count-aware $m\le8$) | PASS 81931 (88.9 s) | PASS 11839 (3.9 s) |
   | `inv7` + cap 448146/100000 (diagnostic only; unsound at $m=8$) | PASS 72261 (73.4 s) | PASS 9407 (2.3 s) |
   | exp-only + cap 454362/100000 (cap reverted) | TIMEOUT 120 s | TIMEOUT 120 s |
   | exp-only + cap 448146/100000 (this source) | PASS 170335 (213.3 s) | PASS 274363 (568.7 s) |

   Count-aware water-level bounds close the band several times faster at the
   tightened cap, and the cap tightening itself is not an obstacle (both
   count-aware variants pass there). The exp-only variant pays for
   count-freedom with roughly 2–50× more work in the band — affordable, but
   the reason short budgets fail. A concurrent piece-split run
   (`resume.py`/`resume.log`/`checkpoints/`, 64 exact dyadic pieces per
   slice, unchanged recursion) also closed slices 7–10 with different,
   larger counts (1511760/1756754/1820210/1190210), corroborating closure
   by a second subdivision tree.
3. **Scope conditions that remain (not coverage gaps)** — the exclusion
   holds for every $k\ge9$ only conditionally on: the pinned nine-cost
   witness $U_9^{\rm new}$ and the inherited strict decrease of $\gamma_k$
   (`continuous/ADJACENT.md`), cited not re-proved; the per-$k$ SPLIT_JOINT
   regimes for the $.17$ chamber bound (§5.3); TOP_FLOOR/FULL_ORDER chamber
   checkers at cap $91/20$; and the attaining fully-active normalization.
   The first-drop exclusion alone does not finish the $k\ge9$ unrestricted
   reduction: the inactive branches $j=1,2$ and the diagonal global minimum
   at $k=9$ remain open as stated in [drop](../drop/README.md) §5. $k=8$ is
   out of scope for this cap (§5.2).

## 7. Replay

```sh
python3 -B replay.py --archive-only   # source hash, exact cap chain, count-free
                                      # bound mirrors, transcript check; no build
python3 -B replay.py --run            # additionally rebuilds and reruns every
                                      # present slice, one process at a time
```

Standalone: stdlib only, zero floats in all arithmetic checks, assertions
enabled; reads the pinned `unified-k/breaker/witnesses_k8_9_10.json` and the
original eight-lab source (read-only) to confirm it is untouched. Build
flags: `-std=c++17 -O3 -fno-fast-math -ffp-contract=off`, IEEE binary64
round-to-nearest, gradual underflow, `FLT_EVAL_METHOD=0` (checked at runtime
by the binary itself).

## 8. Scope and limitations

This is a computer-assisted analysis note, not an end-to-end formal
certificate. A width/node guard trip or a missing slice is **not** a
certificate of anything. Inherited theorems (strict decrease of $\gamma_k$,
attainment, the chamber checkers, SPLIT_JOINT regimes, the $k=8$ branch
exclusions) are cited, not re-proved. Nothing here asserts that $\gamma_9$
equals any value or that the unrestricted $k\ge9$ reduction is complete.
