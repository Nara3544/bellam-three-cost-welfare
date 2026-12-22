# Count-free first-drop cover at exact cap 4071/1000 (scope k >= 110)

**Question (from thread 7e60c247).** In the shared bellam-three-cost-welfare
audit: the count-free first-drop verifier of
[general-lab/drop-uniform](../drop-uniform/README.md) (water-level bound
`inv7` removed entirely, cap 448146/100000) left slices 7–10
(A in [0.5625, 0.8125]) as explicit missing slices. The activation-bridge
([../activation-bridge](../activation-bridge/README.md)) supplies the odds cap
4.071 for every k >= 110. Rerun the count-free verifier with the **exact**
cap 4071/1000, targeting missing slices 7–10 first, then the full cover if
feasible; verify all cap monotonicity including positivity; subdivide or
diagnose if slow.

**Answer in one paragraph.** All 30 slices **PASS** at cap 4071/1000
(6,601,778 outer nodes, 103.9 s summed real time, single core, no guard
trip), including the four previously missing slices 7–10 (slowest 16.8 s; no
subdivision or diagnosis was needed). Every one of the 23 cap uses in the
source is an upper-bound use, and every positivity side condition the
direction arguments rely on was re-verified — the cap-value-dependent ones
exactly, in rational arithmetic (§3, §4). The exact chain
kappa_k < 4071/1000 <= binary64 cap holds for **every k >= 110** (all 30
activation-window chord witnesses replayed, max window cap == 4071/1000
exactly, §4), box containment and chamber-constant fits hold (§5), and the
retained count-free bounds are sound at the k >= 110 hazard count
m = k-1 >= 109 (§6). The count-free first-drop exclusion is therefore
**closed for every k >= 110**, conditional on the cited inherited theorems
(§8). For 9 <= k < 110 this cover certifies nothing (the cap is too tight
there); [drop-uniform](../drop-uniform/README.md) remains the partial k >= 9
certificate (26/30 slices).

## 1. Source changes (exact)

[verify_order_split_drop_110.cpp](verify_order_split_drop_110.cpp),
SHA-256 `c50862312c8a77d5bb141b3dc1083e92481b4d061b0817a523231a72b3df3bb2`,
is byte-identical to
[../drop-uniform/verify_order_split_drop_uniform.cpp](../drop-uniform/verify_order_split_drop_uniform.cpp)
(SHA-256 `a3b3b14556ee66da3d5c3b4a656a6efd78907c9ff17adfc16aaee580dcd5e97f`)
except **two** edits, verified by reconstruction in replay Part 1 (not just by
`diff`):

| # | drop-uniform | drop-110 |
| --- | --- | --- |
| 1 | header comment (cap 448146/100000) | header comment (cap 4071/1000, k >= 110) |
| 2 | `I k=(I(448146)/100000).h` (line 87) | `I k=(I(4071)/1000).h` (line 88) |

All interval arithmetic, logarithm certificates, chamber constants, cover
protocol, guards and slice geometry are untouched; `inv7`/`inv8`/`powp`
remain absent (count-free). The drop-uniform and original eight-lab sources
were verified untouched (replay Part 1).

**The cap value itself.** `I(4071)/1000` is exact rational interval
arithmetic: the binary64 initializer evaluates to
`k = 4.0710000000000015` (bits `0x401048b439581064`), which is **>= 4071/1000
exactly** (margin 1.51e-15 > 0) — computed by a Python binary64 mirror and
cross-checked against a probe compiled from the source's own helper lines
(replay Part 2 / Part 7). "Exact cap 4071/1000" therefore means: the rational
4071/1000, enclosed upward, never a rounded-down decimal literal.

## 2. Run record

Full record in [TRANSCRIPT.md](TRANSCRIPT.md); raw logs in
[logs/](logs/). Machine: Apple M5 (arm64), `g++` = Apple clang 21.0.0, flags
`-std=c++17 -O3 -fno-fast-math -ffp-contract=off`; the binary self-checks IEEE
binary64, round-to-nearest, gradual underflow, `FLT_EVAL_METHOD==0` and the
bit layout at startup. **Single core**: `run_cover.sh` runs exactly one slice
process at a time, sequentially over slices 0..29.

- **Targeted first — missing slices 7–10** (300 s budget probes, one at a
  time): PASS 7 (33169 nodes, 15.7 s), PASS 8 (30053, 16.0 s), PASS 9
  (18605, 7.3 s), PASS 10 (8359, 1.9 s). At cap 448146/100000 these slices
  had no completion within budgets up to 840 s.
- **Full cover**: all 30 slices PASS, 6,601,778 outer nodes total, 64 s wall
  (103.9 s summed real). No width/node guard trip ("stop" line) in any log;
  every exit code 0. Slowest slice 16.8 s — **no slice was slow, so no
  subdivision or diagnosis was needed**.
- **Verification pass**: `replay.py --run` rebuilt from source, reproduced the
  cap bits via the compiled probe, replayed all 30 chord witnesses, and
  reran every slice one at a time — **all 30 counts reproduced exactly**
  ([logs/replay-run.log](logs/replay-run.log)).
- Every present slice needs fewer or equal outer nodes than at cap
  448146/100000 (table in TRANSCRIPT.md). Node counts are empirical, not a
  soundness argument; soundness is §3–§6. Why the middle band closes at the
  tighter cap is consistent with the strengthened upper-bound uses (e.g. the
  odds-exclusion test `kl.l > k.h` and the A-floor `al >= c/(k+1)`), but no
  instrumented diagnosis was run — that mechanism is an unverified
  observation, not a finding.

## 3. Cap-direction audit (monotonicity, incl positivity)

**Principle** (as in drop-uniform §2). Every test is sound for any
initializer `k` with `K <= k` (K = true attaining odds) iff `k` is only ever
used as an *upper* bound on K. Tightening 448146/100000 -> 4071/1000 then
preserves soundness wherever 4071/1000 still upper-bounds K — which §4 shows
holds for every k >= 110. Individual tests get stronger or weaker pointwise
(empirical, §2); the audit is what guarantees soundness.

**Inventory** (pinned syntactically by replay Part 4: 24 cap-variable lines =
1 initializer + 23 uses, `kl.l>k.h` twice; any edit to a cap use breaks
replay). All 23 uses are upper-bound uses; **no use requires k <= K**:

| Line | Use | Direction required | Positivity side condition |
| --- | --- | --- | --- |
| 88 | initializer `I(4071)/1000).h` | k >= K needed | k > 0: binary64 cap 4.0710000000000015 > 0 (exact, Part 2) |
| 90 | `d.l>=(k*r).h` | K r <= k r (test delta < K r) | r >= 0 |
| 94, 119 | `kl.l>k.h` | kl <= K <= k since kl=(c+dH)/g <= (C+delta H)/G = K | numerator c+dH >= 0 (c >= 1+r > 0, d >= A.l^2/2 > 0) |
| 95 | `G=((c+d*H)/k).l` | k upper in denominator lowers the bound on G_true=(C+delta H)/K | numerator >= 0 (as above) |
| 97 | `(k*g-c)/H.l` | delta H = KG-C <= k g - c | k g - c >= KG - C = delta H >= 0 (k>=K, g>=G, c<=C; delta>0, H>=0); H.l>0 guarded |
| 100 | `th=(k*g+(1+r+A)*H)/((1+r)(1+H))` | C(1+H) = KG+(1+r+a)H <= k g+(1+r+A)H; th upper-bounds 1/q | numerators >= 0 |
| 101 | `dh=min((k*r).h,((k*g-1-r-al)/(1+H)).h)` | delta < K r <= k r; delta(1+H) = KG-1-r-a <= k g-1-r-al | k g - 1 - r - al >= KG-1-r-a = delta(1+H) >= 0; 1+H >= 1 > 0 |
| 105 | `dh=min(dh.h,((k*(1+eu)-R*t*(1+H)/(1-u))/(R/sq(r)+eu/R)).h)` | FIRST_GLOBAL bound N(e)/D(e) increasing in e; k upper in N | derivative numerator k(R^2-r^2)/(R r^2) + T/(1-u) > 0 needs only k>0, R=r+u>=r, T>=0; 1-u>0 guarded (u.h<1 on this path) |
| 109 | `...-k*(1+eu)).l>0` | paired with line 105; k upper in the subtracted term | 1+eu >= 1 > 0 (eu >= 0) |
| 120 | `al=max(al.l,(c/(k+1)).l)` | k+1 upper in denominator lowers the bound on a | c >= 0, k+1 > 0 |
| 122 | `dn=max((d/k).l,...)` | d/k lower-bounds delta/K | d >= 0, k > 0 |
| 123 | `du=min(r.h,((1+eu-R*t*(1+H)/(1-u)/k)/(...)).h)` | t/k lower-bounds 1/(qK), subtracted | t >= 1 > 0, k > 0, 1-u > 0 |
| 124 | `Z=(1+H)*max((c/k).l,((1+r+al)/k+dn).l)` | k upper in denominators | numerators c, 1+r+al >= 0 |
| 146 | `B=(H+c/A)/k` | lower bound on (H+C/A)/K | H+c/A >= 0, A >= 1/8 > 0 |
| 156, 184 | tests `...-k*g).l>0`, `...-k*gg).l>0` | k g upper-bounds K G | k > 0, g.h >= G >= 0 |
| 185 | `zz=(1+H)*max((cc/k).l,...)` | k upper in denominators | cc=(1+r)*inv >= 1+r > 0 |
| 191, 200, 221 | `required/req/req1 = ... + (ch*(1+H)/(1-b)-y*H)/k` | grouped numerator positive, so /k lower-bounds /K (ORDER_SPLIT: group terms before replacing K by kappa) | **grouped numerator >= 1 > 0, cap-independent**: ch >= 1, 0 <= b < 1 (point interval, guarded), 0 <= y <= 1, H >= 0 give ch(1+H)/(1-b) - yH >= (1+H) - H = 1; 1-b > 0 (else interval division aborts) |
| 207 | test `V*(H+cc/A)/k+...>1` | (H+cc/A)/k lower-bounds (H+C/A)/K | numerator >= 0 |
| 226 | `dn1=max(dn.l,((ca-1-r-A)/k).l)` | binds only when positive (max with dn.l >= 0); then k upper in denominator | ca-1-r-A >= 0 on the binding branch; ca <= C |
| 227 | test `(ca/k+dn1*H-gd).l>0` | ca/k lower-bounds C/K | ca >= 1+r > 0 |

**Positivity summary.** Every side condition above is either (a)
*cap-independent* — it follows from endpoint orderings (c<=C, d<=delta,
g>=G, al<=a, ...) plus k >= K > 0, not from the cap's numerical value; or
(b) *cap-value-dependent* and verified **exactly** in replay Parts 2–3:

- binary64 cap >= 4071/1000 (margin 1.51e-15 > 0), cap < 4.36 (margin
  0.289), cap < 91/20, cap < 7, cap > 0;
- every window margin cap_w - (A_lo + delta_w) > 0 (tightest 4.44e-5,
  window 1501–2400, cap 501/124);
- box-containment margins (§5).

## 4. Exact odds-cap chain for every k >= 110

Replay Part 3 parses the 30-row window table from the pinned
activation-bridge verifier (SHA-256 pinned; wave3 `verify_chord.py` /
`verify_cubic_chord.py` also pinned) and re-verifies, in exact rational
arithmetic: FAMILY bracket for the scripts' bases; A_lo = g0/(1-g0) =
4.037878172045 > 4.037; per window — direction (witness at m = k_lo - 1),
cap fits (A_lo + delta_w <= cap_w and A_hi + delta_w < cap_w), contiguity
(the 30 rows tile [110, infinity) with no hole), and a full chord-witness
replay with positive excess (linear work). **Max window cap == 4071/1000
exactly** (window 110–112); every cap_w <= 4.36 and <= 91/20.

Conclusion (conditional on the cited theorems — chord-witness semantics
CHORD_WITNESS / DIAGONAL_TELESCOPING, staircase feasibility, strict decrease
of gamma_k per continuous/ADJACENT): for every k >= 110,

```
kappa_k <= kappa_{k_lo} < A_lo + delta_w <= cap_w <= 4071/1000 <= binary64 cap,
```

so the cover cap upper-bounds the true odds at every k >= 110, including
k >= 6001 (the m = 6000 witness is among the 30 replayed here). *Note on the
cited source:* the activation-bridge prose says "31 windows" but its pinned
table has 30 rows; the contiguity check confirms the 30 rows tile
[110, infinity) completely, so the prose off-by-one does not affect the cap
chain. Recorded here, not fixed (write scope is drop-110/ only). The
activation-bridge "first gap" at k >= 6001 (BANDED_STARTUP count-freedom)
concerns the *activation* composition, not the odds cap; it is listed in §8.

## 5. Box containment and chamber constants (exact)

Under the binary64 cap K_bin (replay Part 3, exact rationals):

- A >= 1/(K+1) = 0.197199763360 > 1/8 — the box bottom holds; slice 0
  (A <= 0.1875) lies entirely below 1/(K+1) (a priori infeasible, still
  covered by the run);
- H <= 2K/A <= 2K(K+1) < 41.288082 < 128 — box top holds;
- A < ln(1+K) < 2 since 1+K < e^2 (10-term series lower bound on e, exact);
- r < 4 inherited from K <= 91/20 (K_bin < 91/20 exact).

Chamber constants: TOP_FLOOR .03(1+r) < P and FULL_ORDER h <= 3/20 are
certified at cap 91/20 by count-free checkers, and K_bin < 91/20; SPLIT_JOINT
P < .17(1+r) regime (4.36, infinity) for k >= 13 applies at every k >= 110
since the true odds are < 4.071 < 4.36 (exact margin 0.289). Count-floor
existence: in the first-drop setting m = k-1 positive ranks remain
(inherited: eight-lab order-split-witness-cap AUDIT.md, "exactly seven
positive ranks remain" at k = 8), so at k >= 110, m >= 109 >= 2 and both
exp floors always exist (chamber P >= .03(1+r) > 0 forces j >= 2).

## 6. Count-freedom

Byte-identical to drop-uniform except the cap: `inv7`/`powp` absent, exactly
4 `exp1(` uses, all count-free. The retained degree-10 exponential lower
bounds on 1/q are sound at any positive-hazard count m >= 1 (one floor:
1/q >= exp(A-a_1)/(1-a_1), increasing in a_1; two floors: same with two
distinct floored coordinates). Replay Part 5 mirrors this exactly at
**m = 109** (the k = 110 first-drop count) on an explicit equal-coordinate
vector summing to 4/5: one-floor bound 2.225601164314 and two-floor bound
2.225661404055 both <= true 1/q = 2.232116467700. The cover's arithmetic is
therefore sound for all k >= 110 simultaneously, subject to the cover closing
(§2: it does).

## 7. Replay

```sh
python3 -B replay.py --archive-only   # Parts 1-6: source integrity, cap
                                        # mirror, cap chain + witness replays,
                                        # cap-use inventory, count-free mirror,
                                        # transcript cross-check; no build
python3 -B replay.py --run            # additionally: rebuild, compiled cap
                                        # probe, rerun all 30 slices one at a
                                        # time (single core)
```

Stdlib only, plus **read-only imports** of the wave3 chord-witness modules
needed to replay the cap chain — the same precedent as
activation-bridge/verify_activation_bridge.py; those files are pinned by
SHA-256 and never modified. (Deviation from drop-uniform's zero-import
convention, justified: drop-110's cap source lives in wave3, not in a JSON
witness file.) Zero floats in all arithmetic checks except the explicitly
labeled Part 2 binary64 mirror. Assertions always enabled. Build flags as in
§2; the binary self-checks IEEE conformance at startup.

Files in this directory: `verify_order_split_drop_110.cpp` (verifier),
`run_cover.sh` (single-core cover driver), `replay.py` (audit/replay),
`README.md` (this note), `TRANSCRIPT.md` (run record), `logs/` (raw per-slice
logs, cover summary, probe logs, replay-run log).

## 8. Scope: what is proof and what is partial evidence

**Established — conditional proof** (each condition cited, not re-proved
here): for every k >= 110, given (i) the replayed chord witnesses and their
cited semantics, (ii) strict decrease of gamma_k (continuous/ADJACENT),
(iii) the inherited first-drop reduction framework and chamber checkers of
eight-lab/order-split-witness-cap and general-lab/drop, and (iv) IEEE
binary64 conformance self-checked by the binary: the true odds satisfy
kappa_k < 4071/1000 <= cap; every cap use is an upper-bound use with its
positivity side conditions verified (§3); the box contains every feasible
point (§5); all 1/q bounds are count-free and sound at m = k-1 >= 109 (§6);
and all 30 slices of the directed order-split cover returned PASS with no
guard trip (§2, reproduced once from a fresh build). **The count-free
first-drop exclusion is closed for every k >= 110** — no missing slices, no
partial bands.

**Partial evidence / not established:**

1. This is a computer-assisted interval cover, not an end-to-end formal
   certificate; a guard trip or timeout would not have been a certificate
   either (none occurred).
2. Inherited theorems are cited, not re-proved: strict decrease, attainment,
   witness semantics, the chamber checkers (TOP_FLOOR, FULL_ORDER,
   SPLIT_JOINT regimes), and the first-drop reduction semantics.
3. **k < 110 is out of scope.** The cap 4071/1000 does not upper-bound the
   true odds below 110 (e.g. kappa_9 < 4.48146 and kappa_10 ~ 4.4328 both
   exceed 4.071; no activation window covers k < 110). For 9 <= k < 110 the
   certificate remains drop-uniform's 26/30-slice cover at cap
   448146/100000, whose slices 7–10 are still missing there.
4. The first-drop exclusion alone does not finish the unrestricted reduction
   at any k (inactive branches j = 1,2 and the diagonal global minimum remain
   open, as in general-lab/drop §5). Composing with FULL_ORDER at k >= 110
   additionally inherits the activation-bridge k >= 6001 seam
   (BANDED_STARTUP's count-freedom asserted, not argued) — outside this
   note's scope.
5. Empirical observations are labeled as such: node-count comparisons
   (§2), the plausible mechanism for the middle band closing (§2), and the
   activation-bridge prose "31 windows" vs 30 table rows (§4, noted, not
   fixed).
6. Nothing here asserts gamma_k equals any value, or that the k >= 110
   unrestricted reduction is complete.
