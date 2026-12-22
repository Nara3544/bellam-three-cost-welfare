# Objections and open soundness gaps

Companion to [REPORT.md](REPORT.md). Each objection states the target, the
evidence, and what would resolve it. Slice-run references are to
[reproductions/results.log](reproductions/results.log).

## O1 — drop-uniform "missing slices 7–10" / "cover not closed" (refuted on all four slices)

**Target.** `general-lab/drop-uniform/README.md` §4, §6.1 and
`TRANSCRIPT.md`: slices 7–10 are "explicit missing slices"; "the cover is
not closed"; "the count-independent first-drop exclusion therefore remains
incomplete".

**Evidence.** The archived final binary (SHA `a3b3b145…`, built with the
documented flags) completes **all four** recorded-missing slices on the same
machine model the README cites, single core: `PASS 7 170335` (~220 CPU-s),
`PASS 8 267115` (~1090 CPU-s), `PASS 9 400573` (~1680 CPU-s),
`PASS 10 274363` (~855 CPU-s). Node counts are IEEE-deterministic given
source + flags; a deterministic program cannot "not finish" — it finishes
with a fixed count. The recorded budgets (120 s, 300 s) are far smaller than
the required CPU times; the 840 s slice-7 attempt is consistent with CPU
starvation under load (during this audit the same machine showed wall =
1.3–1.6x CPU time on loaded runs, load average 2.4–7.5 from unrelated
processes). `replay.py` contains no timeout mechanism; the budgets were
external wall-clock kills.

**Resolution.** Rerun slices 7–10 with CPU-time budgets ≥ 2x the observed
CPU times on an unloaded core and record PASS lines (done here; see
[reproductions/results.log](reproductions/results.log)). The "cover not
closed" conclusion should be withdrawn.

## O2 — drop-uniform §6.2 causal claim: "exp-only times out at both caps; the band is closed by no exp-only variant; the gap is structural" (refuted)

**Target.** `general-lab/drop-uniform/README.md` §6.2–6.3 and
`TRANSCRIPT.md` cause-isolation table: exp-only at cap 454362/100000 and at
448146/100000 both "TIMEOUT" on slices 7 and 10; "The band is closed by
any count-aware water-level bound at the tightened cap, and by no exp-only
variant at either cap. The blocker is therefore the removal of the
water-level bound … not the cap tightening"; "the gap is structural
(water-level vs exponential), not a Taylor-degree issue".

**Evidence.** (a) All four band slices close exp-only at cap 448146/100000
(O1). (b) The v1 diagnostic binary (hardened exp-only at cap 454362/100000 —
exactly their "cap reverted" row) **passes slice 7 with 212997 nodes in
~322 CPU-s**; their recorded "TIMEOUT 120 s" was a budget artifact, not
non-closure. (c) The quantitative picture is ordinary strength
ordering, not a structural gap: on slice 7, inv7+hardened = 94175 nodes,
exp-only+hardened at 4.48146 = 170335, at 4.54362 = 212997, at (91/20).h =
217711, exp-only+loose at 91/20 = 227829 (all reproduced); per-node cost of
hardened arithmetic is ~5x the original's margin arithmetic. inv7
accelerates the band ~1.8–3x in nodes; it does not open/close it. (d) Their
own inv8 variant (`general-lab/drop-nine`) passes all 30 slices at the same
cap — consistent with inv8 being stronger, not with exp-only being unable
to close.

**Resolution.** Withdraw or qualify the "structural gap" language; restate
the diagnostics as wall-clock observations with CPU times attached.

## O3 — teamB original arithmetic is not machine-certified (open)

**Target.** `wave3/teamB_localization/verify_order_split.cpp` (SHA
`5daec4c2…`), whose PASS record `ACTIVE_REDUCTION.md` step 3 relies on.

**Gaps.**
1. `lo/hi` use a fixed margin `x∓(|x|·2^-51+2^-1000)` instead of directed
   `nextafter`. Analytic review (REPORT §1) finds this sound for single
   operations with ~4x margin over the 0.5-ulp error, including subnormals
   via the absolute term — but nothing in the binary checks it, and the
   margin argument is not machine-verified.
2. `logR` evaluates a bare-double atanh series with a bare `log2` literal
   (`0.6931471805599453`) and wraps the result in a fixed ±1e-10 slack, with
   no input guards. The slack covers the series tail (~1.1e-13), double
   rounding (~1e-13 at the reachable argument sizes, since r.l ≥ ~2.4e-7 by
   the width guard and log compresses division error by 1/(1+x)), and the
   log2-literal error (≤ 28·2.4e-17) — analytically sound with ~300x margin,
   but again uncertified in code. Bad inputs (r.l ≤ 0, overflow) are not
   guarded; they surface only indirectly as NaN → `abort()` in `operator/`
   or as non-rejection → width-guard trip (fail-closed, but by accident of
   structure, not by design).
3. No runtime checks of IEEE binary64 layout, rounding mode,
   `FLT_EVAL_METHOD`, or gradual underflow (the hardened lineage checks all
   of these at startup and aborts otherwise). On a non-conforming platform
   the original would fail silently-unsound rather than fail-closed.

**Resolution.** Either machine-check these properties (the hardened
lineage's `bit_layout`/mode checks plus exact rational checks of the log
constants, as in `eight-lab/order-split-witness-cap/AUDIT.md`), or rerun the
cover with hardened exp-only arithmetic at the same cap — variant **v4**
(cap `(I(91)/20).h`, inv7-free, hardened). v4 slice 7 is already done:
`PASS 7 217711` (~314 CPU-s), closing the most contested slice with
certified arithmetic; extending v4 over slices 8–10 and the remaining
slices would fully substitute for the original's loose-arithmetic record.
Note v4's cap is a point at the outward upper endpoint, ~1 ulp above the
original's interval cap; per the cap-direction audit this is sound and
negligibly stronger (v4 needs fewer nodes than the original on slice 7:
217711 < 227829, consistent with its narrower intervals).

## O4 — ORDER_SPLIT run-evidence hygiene (mitigated, not fully closed)

**Target.** `wave3/teamB_localization/ORDER_SPLIT.md` run record (12,523,262
nodes).

**Evidence.** The note itself states the original parallel shell driver
"did not propagate every process exit status" and that PASS lines were
checked manually in logs. Independent sequential single-core reruns on this
machine reproduce the documented counts **exactly** on all six slices run
so far (29, 12, and the entire contested band 7–10: 227829, 406123, 761797,
814355), which substantially mitigates the propagation caveat for those
slices. No archived per-slice logs exist in the tree to check the remaining
24 slices against.

**Resolution.** Complete the 30-slice sequential rerun (24 slices remain;
the contested band 7–10 is already verified exact) and archive the log
alongside this note.

## O5 — analytic ORDER_ROWS/ORDER_SPLIT basis rests on finite regressions (open, pre-existing)

**Target.** `ORDER_ROWS.md`, `ORDER_SPLIT.md`, `ACTIVE_REDUCTION.md` step 3.

**Evidence.** `ORDER_ROWS.md` states "Uniform positivity is open"; closure
is delegated to the cover. The identity checks (`verify_order_rows.py`,
1792 identities on one rational family with 2–8 ranks; `verify_order_margin.py`
on seeded examples) are finite regressions, not derivations.
`ACTIVE_REDUCTION.md` marks the analytic and implementation review of step 3
as outstanding. This audit did not re-derive the scalar inequalities; it
verified only that all four cover programs implement line-for-line
identical test bodies (REPORT §1) and that the cap-direction audit
(drop-uniform §2) holds on spot-check.

**Resolution.** Independent re-derivation of the ORDER_ROWS identities and
the ORDER_SPLIT scalar reductions, or a machine-checked proof of the
implemented tests against the stated necessary conditions.

## O6 — scope caveat: cap-conditional, not actual-odds (pre-existing, restated)

Per `general-lab/drop/README.md` F5/CE-2, first-drop profiles inside the
cover box exist at in-gap odds below K₊ with S_raw > 1; the cover excludes
them only through the attaining-structure necessary conditions with K
replaced by cap upper bounds. All conclusions here are therefore
cap-conditional (cap 91/20 for k ≥ 8; cap 448146/100000 for k ≥ 9) and
conditional on the inherited strict decrease of γ_k and the pinned witness
data. Nothing in this note identifies actual attaining odds.
