# Audit of TAIL.md and verify_tail.py (the 6001–11600 seam substitution)

**Scope.** The initial audit ([README.md](README.md) §3) flagged the
6001–11600 seam: `CHORD_WITNESS.md` extends `BANDED_STARTUP` (titled
k≥11601) down to k≥6001 "without needing its buyer rounding step", and
that count-freedom was asserted, not argued. [TAIL.md](TAIL.md) now
supplies the argument and [verify_tail.py](verify_tail.py) replays the
band certificate with the buyer-grid exec excised. This audit checks
every analytic count dependency (S54, BRIDGE, PROJECTED, the inactive
mass inequalities, the attaining canonical normalization), the witness
direction, and replays both modes with exact count comparison. No git,
no delegation; the only file written is this one.

**Verdict.** The substitution is sound and the seam is closed at note
level. All replays pass; both modes reproduce the nine documented counts
exactly; the excision is provably count-neutral. Objections below are
minor or documentary; none blocking.

## 1. What verify_tail.py removes — verified exactly

- The excised region `s[i:j]` is exactly the two-line buyer-grid exec
  `exec(edit((here/'verify_buyer_grid.py').read_text(),[...]),{'delta':delta})`
  (one `exec(`, two newlines — the script's structural assert holds).
- The remainder of `verify_bands.py` contains **zero** references to
  buyer/grid/N=11600/N=58000 (grep-verified). The buyer-grid exec ran
  with a fresh globals dict `{'delta':delta}`, so no name leaks into the
  remainder; the remainder runs to completion without it in both modes.
- Direct with/without comparison: `verify_bands.py` (with grid) and
  `verify_tail.py` (without) produce **bit-identical** length
  subdivisions and nine band counts (boxes, cells, depths) in both
  modes; the only output difference is the removed
  `PASS buyer grid 11600` line. The excision is count-neutral, and the
  buyer grid's only role in the original script was its own odds check
  (δ<.0006 for k≥11601) — the input the chord witness now replaces.

## 2. Replay results (all exit 0, exact rationals / fixed point)

| Run | Result |
|---|---|
| `python3.11 -B verify_activation_bridge.py` (0.6 s) | FAMILY bracket OK; A_lo=4.037878172045>4.037 (margin 8.78e-4); all 31 windows pass direction (m+1=k_lo), cap fit, contiguity, witness replay; **6001+ row: m=6000, δ=.0006, cap=501/124, excess=842286**, margins 1.84e-3/1.84e-3 |
| `python3.11 -B verify_chord.py` (0.2 s) | `PASS chord 6001 excess in trillionths 842286` — the exact tail chord input replayed from source (`witness(6000, g0/(1-g0)+F(6,10000))`), independent of the embedded table |
| `python3.11 -B verify_tail.py` (C++, 1.6 s) | 9× `PASS length` (subdivisions **83 97 91 139 57 83 59 47 45**); nine bands PASS; no buyer-grid line |
| `python3.11 -B verify_tail.py --python` (16 s) | identical subdivisions; identical counts; `Max sum (scaled) 2419636640193` |
| `python3 -I verify_S.py` (S54 certificate) | data hash `3f3f7edd…ca3b` and script hash `9f44a160…0141` match S54.md; "17 intervals, 4360 mesh cells", least margin 62114217099 = **0.062114217099** (matches doc) |
| `python3.11 -I verify_projected.py` (PROJECTED certificate) | data hash `51753396…bbb0` and script hash `0cac257a…26b8` match PROJECTED.md; "150 intervals, 19928 mesh cells", least margin 5183625792 = **0.005183625792** (matches doc; least at band ending 30) |

**Exact count comparison (tail C++ vs tail Python vs BANDED_STARTUP.md):**

| band | boxes (all three identical) | cells | depth |
|---|---|---|---|
| [1,20] | 10133 | 42538 | 26 |
| [20,24] | 9877 | 78064 | 28 |
| [24,29] | 72829 | 1590993 | 38 |
| [29,30] | 3995 | 31177 | 31 |
| [30,32] | 4561 | 19014 | 27 |
| [32,36] | 7467 | 33065 | 28 |
| [36,42] | 17199 | 100493 | 30 |
| [42,48] | 21987 | 151978 | 31 |
| [48,54] | **28477** | 222924 | 32 |

Boxes match BANDED_STARTUP.md's documented "C++ integral counts"
(10133 9877 72829 3995 4561 7467 17199 21987 28477) exactly; cells and
depths match BANDED_REVIEW.md §7 exactly; the Python max scaled sum
2419636640193 matches BANDED_STARTUP.md exactly. TAIL.md's claim "All
nine C++ box counts match BANDED_STARTUP" is **verified**, in both
modes, with C++ and Python agreeing exactly per band.

## 3. Analytic count dependencies — each checked

- **Odds input (replaces the buyer rounding).** Independent exact
  rational computation confirms the sandwich
  `4 < A_lo=4.037878172… < A_hi=4.037884894… < 501/124−.0006`, with
  `g0=.8015037351341863 < FAMILY_lo` and `FAMILY_hi < .801504`, so
  `A_lo < A < A_hi`. Chain: witness at m=6000 gives
  `K_k < A_lo+.0006` for all k≥6001; `A > A_lo` gives
  `K_k − A < .0006`; nesting (γ_k≥Γ) gives `0 ≤ K_k − A`;
  `A_lo+.0006 < A_hi+.0006 < 501/124` gives the cap;
  `4 < A_lo < A ≤ K_k`. This is precisely BANDED_STARTUP's input
  (δ≤.0006, K≤501/124) with strict inequalities. ✔
- **Witness direction.** `witness(m,K)` passing certifies
  `K_D^{(m+1)}<K`; DIAGONAL_TELESCOPING §4 (`γ_k ≤ τ_D^{(k)}`, all
  k≥2, all tie rules, [PROVED]) gives `K_k ≤ K_D^{(k)}`, so
  `K_{6001} < A_lo+.0006` strictly (positive excess 842286/10¹²);
  ADJACENT's strict monotonicity `γ_{k+1}<γ_k` propagates the bound
  **upward** for all k≥6001. The certificate sits at m=k_lo−1=6000
  (asserted for all 31 rows); no window relies on a certificate from
  above its start. The lower bound `K_k ≥ A` comes from class nesting,
  not from the witness. Direction correct. ✔
- **S54.** The finite-k use ("with K in place of A", EFFECTIVE_STARTUP
  §1) needs the ADJACENT §2 binding high test and positive pad (retained
  by reference), the inverse-slope budget S+K, and `K≤501/124` — now
  chord-supplied instead of buyer-grid-supplied, **same cap value**, so
  S54's own certificate (replayed above, at A₀=501/124) applies
  unchanged. "S54 reduces the inactive case to S≤54 at this cap" holds;
  no grid size enters S54. ✔
- **BRIDGE.** §6's rectangle and (10) use A₊=4.05 > K (4.0403…);
  LEVEL §4 needs K<4.1 ✔. BANDED_STARTUP's uses — `p(1+k')=S−1`,
  `k'>1/4.05` ⟹ p<24 for S≤30 (independent check: 29/(1+1/4.05)=
  23.257<24), `G(1)=pk'≤√(2p·4.05)<14` (2·24·4.05=194.4<196) — are
  analytic in p,k,r,L,S with the odds cap only. The Δ≥δ case retains
  BRIDGE §4 at global odds A (the one global-feasibility use outside
  the finite budget) — unchanged by the substitution. The band row
  tables in both startup implementations match BRIDGE §6 / PROJECTED
  exactly ((.60,.03),(.70,.03),(.80,.01),(.80,0),(.90,0),(1,0),
  (1.15,0),(1.30,0); [1,20] base only). No grid size. ✔
- **PROJECTED.** Hypotheses: `0<A≤A₀=501/124`, `20≤S≤54`, and only the
  projected seller's analytic curve conditions — no buyer approximation.
  Instantiating A:=K (≤cap ✔) with Δ:=K−m̄≥0 (m̄≤A≤K ✔) applies the rows
  at K unchanged with original errors; closed bands overlap at 30
  (PROJECTED.md: "bounds apply on closed intervals"), and the wrapper's
  pair logic (base pair (.0024) for band[0]<30; row pair also for
  20≤band[0]<30; row pair only for band[0]≥30; β-shortcuts disabled)
  matches BANDED_STARTUP's text. Certificate replayed above. ✔
- **Inactive mass inequalities / length calculation.**
  `verify_startup_length.py` encodes INACTIVE_MASS (2) (D>0, W bound)
  and QUADRATIC with K=501/124 hardcoded; verify_bands.py's edits
  `C/59`→`C/(end+K)` and `16500/284089`→`x/(1+x)²` implement
  `Qh≥C/(U+501/124)` and `x/(1+x)²>u/(1+u)²` — conservative directions,
  no grid size. Replayed: 9× PASS with subdivisions matching
  BANDED_STARTUP.md. ✔
- **Base-error bounds (S≤30).** Independent exact computation:
  d₀=.135²/(2(24+.135))=3.7756e-4<δ; Δ≥δ error (30/16+1)δ=0.001725<.0024;
  Δ<δ error (30/16)δ+(15/4)(δ−d₀)+d₀=0.0023367<.0024; u≥.135 for all
  U≤30 bands (floors 250,185,140,135 thousandths); AK>16 for the δ/16
  step. All match the script's retained scalar asserts. ✔
- **Attaining canonical normalization.** ADJACENT §1 (attainment at
  every finite k, exactly k costs by the strict step) and §2 (one-high
  worst buyer) are retained by reference and untouched by the
  substitution. ✔

## 4. Objections

1. **Two-script dependency (minor).** verify_tail.py alone does not
   establish δ<.0006 for k≥6001 — the excised buyer-grid exec was the
   original in-script odds check, and its replacement (the m=6000 chord
   witness) lives in verify_chord.py / verify_activation_bridge.py.
   TAIL.md correctly instructs running both, but verify_tail.py in
   isolation would pass with no chord certificate at all. Mitigation
   verified: `verify_chord.py`'s own `__main__` replays
   `witness(6000, g0/(1-g0)+.0006)` directly from source (excess
   842286), so the chord input does not depend on trusting the embedded
   window table.
2. **Lexical excision guard (minor).** The assert
   `s[i:j].count('exec(')==1 and s[i:j].count('\n')==2` is lexical, not
   a parse; it would not detect extra statements smuggled onto the same
   two lines. Direct inspection shows the region is exactly the
   buyer-grid exec, and the bit-identical with/without replay (§1)
   makes the risk theoretical.
3. **Embedded table transcription (minor).** verify_activation_bridge.py's
   window table is hardcoded, not parsed from the scripts. The 6001+ row
   (m=6000, δ=.0006, cap=501/124) was cross-validated against three
   independent sources — verify_bands.py's literals (`delta=F(6,10000)`,
   cap assert `F(501,124)`), CHORD_WITNESS.md (m=6000, .0006, 842286),
   and verify_chord.py's `__main__` — all agree. Separately, that
   script's final `assert prev_hi == 6000 or True` is vacuous; the
   per-row contiguity asserts are the real coverage check.
4. **Cross-note count recurrence imprecision (documentary, no impact on
   TAIL.md).** README.md §3 cites "the nine band counts 4561 7467 17199
   21987 2847x recur unchanged across MOMENT_PRICE, FINITE_GAP and
   BANDED_STARTUP" as plausibility evidence. Direct inspection: the
   [48,54] count is **28477** in BANDED_STARTUP.md but **28473** in
   FINITE_GAP.md, MOMENT_PRICE.md and STEP_LENGTH.md — the "2847x"
   glosses a real difference. Counts depend on each note's length
   floors, not on any grid size, so this does not weaken the
   count-freedom argument; but the recurrence is exact for only four of
   the five upper bands, and TAIL.md's own (narrower) claim — tail
   replay matches BANDED_STARTUP's nine counts — is the one verified
   exact here.
5. **Thin margins (informational).** The chord excess at the tail target
   is 842286/10¹² ≈ 8.4e-7; the Δ<δ base-error bound 0.0023367 sits
   within ~2.6% of the .0024 ceiling; cap margins are ≈1.84e-3. All
   exact-rational and strictly positive, consistent with BANDED_REVIEW
   §8.5's observation on the buyer-grid margins; little room for future
   perturbation of constants.
6. **Scope limits (informational, self-declared).** TAIL.md's last line
   correctly disclaims replaying the other windows' box integrals and
   proving exclusion of strict drops; the million-box certificates for
   windows 110–6000 remain author-run only (README §6). BRIDGE,
   ADJACENT, INACTIVE_MASS, LEVEL and POSTING were checked by reading,
   not execution; the S54 and PROJECTED certificates were replayed here
   with matching hashes and margins. Also documentary:
   verify_projected.py requires Python ≥3.10 (`zip(strict=True)`); the
   system python3 is 3.9.6 and fails with TypeError — reproduction
   needs python3.11 (PROJECTED.md does state "Python 3.10+").
7. **S54's finite-k step is load-bearing by reference (informational).**
   "S54 with K in place of A" is argued in EFFECTIVE_STARTUP §1, not in
   S54.md itself; TAIL.md retains it by reference ("at this cap"). The
   cap hypothesis is now chord-supplied, but the cap *value* is
   identical (501/124), so no new assumption enters.

## 5. Conclusion

The parent's substitution is **verified**. verify_tail.py removes
exactly the isolated buyer-grid exec and nothing else; the remainder is
count-free with respect to the buyer grid (zero residual references;
bit-identical counts with and without the grid, both modes). Every
analytic count dependency of BANDED_STARTUP — S54, BRIDGE, PROJECTED,
the inactive mass inequalities, the attaining canonical normalization —
is retained with its hypotheses still supplied, the cap K<501/124 and
δ<.0006 now coming from the m=6000 chord witness (excess 842286,
replayed twice independently) plus the FAMILY bracket instead of the
11600-cell buyer rounding. Witness direction is correct: the
certificate sits at k_lo−1 and propagates upward via the proved
staircase upper bound γ_k≤τ_D^{(k)} and ADJACENT's strict monotonicity,
with the lower bound K_k≥A from class nesting. Both modes replay with
exact count comparison: the nine box counts 10133 9877 72829 3995 4561
7467 17199 21987 28477, the cells, depths, length subdivisions
(83 97 91 139 57 83 59 47 45) and the Python max scaled sum
(2419636640193) all match BANDED_STARTUP.md exactly, and C++ and Python
agree exactly per band. **The 6001–11600 seam flagged by the initial
audit is closed**: BANDED_STARTUP's remainder applies for all k≥6001
given the chord-supplied input, so the activation chain covers every
k≥110 at note level. The objections above are minor or documentary;
none affects the conclusion. What remains open is unchanged from the
initial audit: the other windows' million-box integral certificates
(author-run only) and the exclusion of strict drops (out of scope here).
