# AUDIT_C2: raw bypass, aligned cone coordinates, and the alleged crossover

**Reviewed version.** `C2.md` SHA-256 `cd7463db207098d3463152e363e7961795d84b55e0db8f2f81bb10a7296735cf`; `c2_crossover.py` SHA-256 `cafce5bbe3a614ad42cb600aee3e60de938ff825ab10f4e13c3e1581a69bdb3c`; `c2_bypass_region.py` SHA-256 `3e69233b541d0f69ac78738d53b10ea33d069e2c92f0297c492d530f6a57c7f8`.

**Verdict.** The objection is sustained. C2 conflates raw wave3 profits with the aligned active-suffix coordinates of `seven-cost/INACTIVE-ONE` §1. Consequently its R1/R2 one-inactive bypass partition and its claimed structural obstruction to the cone proof do not follow. The scalar crossover arithmetic is reproducible, but it concerns a further relaxed inequality system, not a nonempty attaining-seller case and not a boundary of the actual remaining attaining-seller cases.

This audit writes no other project file and uses no git or delegation. The wave3 case split below is conditional on the cited attaining-seller results and their checkers; it is not a new proof of those prerequisites.

## 1. The two uses of `Y_i` are different

In the wave3 notes, `EXPOSURE.md` defines the **raw** high-profit coordinate
\[
 Y_i^{\mathrm{raw}}=\frac{F_i(1-c_i)}{q},\qquad P_i=q/F_i .
\]
`STRICT_RECORD`, `SHARED_RECORD`, `WEIGHTED_PENALTY`, and `INACTIVE_BYPASS` use this raw ordering when they write `Y_1 < max_{i>1} Y_i`.

In `seven-cost/INACTIVE-ONE.md` §1, by contrast, the inactive prefix is removed first, the active suffix is grouped by first-maximizer blocks, and `q\bar Y_i` is the high profit at the **selected endpoint of the block containing active position i**. The note then sets `Y_i=(1+\xi)\bar Y_i` and aligns the active costs to those block endpoints. These are aligned active-suffix coordinates, with a different normalization and indexing from the raw wave3 coordinates. The opening scope of `INACTIVE-ONE.md` expressly says that the proof **“includes bypasses in the active suffix.”**

Thus
\[
 Y_1^{\mathrm{raw}}<\max_{i>1}Y_i^{\mathrm{raw}}
\]
does not imply that the aligned cone coordinates satisfy `Y_2/Y_1>1`, nor does it reverse the coefficient order used after alignment. C2's examples in `c2_ordering_obstruction.py` substitute an arbitrary raw-looking vector for the aligned block vector; they do not test the actual cone domain.

There is also a framework distinction. `INACTIVE-ONE.md` and `SHARP.md` §3 concern the canonical finite high test and strict failures. `LIVE_BLOCK.md`, `STRICT_RECORD.md`, and `WEIGHTED_PENALTY.md` concern an attaining seller and stationarity variations. C2's §2 puts these frameworks side by side but does not prove a bridge from every strict `k=8` failure to the attaining-seller hypotheses. The case table below is therefore a wave3 attaining-seller table, not an unconditional finite-test partition.

## 2. Exact strict/tied/raw-bypass split at `k=8`

There are seven positive ranks. Let `l` be the last inactive high rank (`l=0` if none), and let
\[
 r_0=\min\{i\ge1:Y_i^{\mathrm{raw}}=\max_{j\ge1}Y_j^{\mathrm{raw}}\}.
\]
Under `LIVE_BLOCK`'s attaining hypotheses, the inactive ranks are exactly the first raw record block and `l=r_0` when `l>0`. The least-index/adverse-tie convention is essential.

| Raw relation at the high value | Consequence of `LIVE_BLOCK` | Subsequent cited result |
|---|---|---|
| `Y_1^raw > max_{i>1}Y_i^raw` (strict first record) | `r_0=1`, hence `l=1` | Excluded by `STRICT_RECORD`. |
| `Y_1^raw = max_{i>1}Y_i^raw` (rank one shares the maximum) | The least maximizing index is still 1, so `l=1`; `INACTIVE_STATIONARY` states this explicitly | `SHARED_RECORD` restricts the shared case to the central interval and `WEIGHTED_PENALTY` excludes that closed interval. The documented outer and central closed intervals overlap at `45/128` and `13/32`, so there is no endpoint gap in the stated coverage. |
| `Y_1^raw < max_{i>1}Y_i^raw` (strict later/raw bypass) | `r_0>=2`, hence `l=r_0>=2` | This is **not** an exactly-one-inactive case. Ranks `1,...,r_0` share the inactive first block. |

These three rows are exhaustive. A tie among later ranks does not create a fourth branch: if rank one is below the maximum, the case is already row three; if rank one shares the maximum, least acceptance keeps `r_0=1`. This is also consistent with `SHARP.md` §3's warning that the branch partition counts vanishing **contributions**, not skipped nodes, and that equality of consecutive profits does not create another branch.

The tied exclusion inherits the tie premise discussed in `WEIGHTED_REVIEW.md` objection O1. C2 does not mention that upstream reservation. The table above records the logical consequence **if the cited `SHARED_RECORD`/`WEIGHTED_PENALTY` result is accepted**, rather than claiming to re-prove that premise here.

### 2.1 Adding the live-count results

For an inactive prefix at `k=8`, the number of live positive ranks is `7-l`. The cited results give the following progressively sharper split:

| Results accepted | Live-count consequence | Allowed inactive `l` after the raw split above |
|---|---:|---:|
| `LIVE_BLOCK` | At least three live ranks (one and two live are excluded) | `l=2,3,4` |
| Plus `THREE_LIVE` | Exactly three live is excluded, so at least four live | `l=2,3` |
| Plus `JOINT_GAIN` with `LIVE_JENSEN` | Exactly four live is excluded, so at least five live | `l=2` only |

Therefore, under all of these cited results, the sole remaining inactive-first attaining case is
\[
 \boxed{l=2,\quad \text{five live positive ranks }c_3,\ldots,c_7.}
\]
The first raw record block has length two. In raw coordinates, `Y_2^raw>Y_1^raw` and `Y_2^raw>=Y_i^raw` for `i>2`; ties between the second and later bids are not excluded by `JOINT_GAIN`. In active-position notation this is the `(j,r)=(2,5)` branch targeted by B1, not C2's `(1,6)` branch. If `JOINT_GAIN` is not accepted, the precise conclusion stops at the corresponding row of the table; `l=2` must not be stated unconditionally.

The fully active case `l=0` is separate. `FIRST_GLOBAL` alone restricts it to `Y_1^raw<=max_{i>1}Y_i^raw`; `ACTIVE_REDUCTION.md` is a separate, explicitly conditional full-activation route. C2's R3 cannot be inferred from the inactive-first chain, and its phrase “after all wave3 teamB results” omits these distinct dependencies.

**Consequence for C2.** If R1/R2 are intended as `l=1` cases, they are empty: a raw bypass already forces `l>=2`, while both the strict first-record case and the tied shared-maximum case with `l=1` are addressed by the cited exclusions. If R2 is instead intended to include `l>=2`, it is outside `INACTIVE-ONE`'s one-inactive certificate and requires the multi-atom inactive-prefix analysis. C2 does not distinguish these readings, so its R1/R2 table is not a valid reconciliation in either reading.

## 3. The alleged cone ordering obstruction is not established

C2 §4 lists three alleged load-bearing failures. None follows from a raw first-rank bypass:

1. **Ratio coordinates.** The cone ratios are ratios of aligned active-block profits. First-maximizer block maxima are weakly decreasing as the eligible suffix shrinks, including when raw profits bypass inside a block. C2's raw vector `(1/2,9/10,...)` is not a counterexample to that aligned domain.
2. **Coefficient ordering.** `INACTIVE-ONE.md` §2 assigns the fixed sequence `0, K_*(1-t), K_*+1, ...` in cost order before alignment; that sequence is nondecreasing by construction. The note then explicitly proves that lowering active prices adds weight only at the largest coefficient and reduces the seller mean, so the comparison survives alignment. It does not require raw cost index order to equal raw cutoff order.
3. **Alignment/block structure.** The block grouping is the mechanism that handles active-suffix bypasses. A raw first-block bypass with `l>=2` violates the **one-inactive-prefix hypothesis** of `INACTIVE-ONE`, rather than demonstrating that its aligned active `Y_i` become unordered.

The actual transfer issue at the remaining `l=2` case is different: the low prefix is `{0,c_1,c_2}`, a three-atom prefix, whereas `INACTIVE-ONE` uses the two-atom conditional mean `w` of `{0,c}` and its associated `\xi` and shading estimates. There are five live positions before any block pooling, not six. Those changes require a new derivation and certificate; they do not justify C2's claim that the `k=7` cone proof already fails for every active-suffix bypass “at any k.” The latter claim is directly contradicted by `INACTIVE-ONE.md`'s stated scope.

## 4. Crossover replay: arithmetic versus logical meaning

### 4.1 What reproduces

I ran, with assertions enabled and without writing bytecode:

```sh
python3 -B c2_crossover.py
python3 -B c2_bypass_region.py
```

Both exited successfully. The first reproduced the bracket around `Q_1* = 0.741696546478328...` and the displayed gap values. The second reproduced `163,940` surviving tuples.

The scalar calculation can also be checked independently. Put `x=Q_1`, `K=91/20`, `C_1=5/4`, and
\[
 b_0(x)=\frac{29/20-x}{Kx}.
\]
For C2's `gap` function, exact algebra gives
\[
 \operatorname{gap}(x)
 =4(1+b_0)(1-x)\frac54-Kx^2(1-b_0)^2
 =\frac{N(x)}{1820x},
\]
where
\[
 N(x)=-12321x^3-662x^2+3359x+2900.
\]
Moreover
\[
 N'(x)=-36963x^2-1324x+3359,\qquad
 N'(37/50)=-\frac{44654247}{2500}<0,
\]
and `N''<0` for `x>0`. Thus `N` is strictly decreasing on `[37/50,1]`; the one-crossing scalar root is real. **The root arithmetic is not the principal error.**

### 4.2 Why the crossover claim does not support C2's R1/R2

1. **It uses the wrong inactive-block normalization for the post-`WEIGHTED_PENALTY` bypass.** C2's script explicitly calls `Q=Q_1` the “tightest case `l=1`, `F=F_1`.” But after the raw split above, a surviving bypass has `l>=2`. Since `F=F_l>F_1` and the added mass is positive,
   \[
   Q=\frac q{F_l}<\frac q{F_1}=Q_1 .
   \]
   Hence `Q=Q_1` cannot represent that remaining case. An instrumented read-only replay of C2's scan found `64,494` of the `163,940` tuples with `Q=Q_1` and `99,446` with `Q<Q_1`; all five largest-margin examples printed by the script use `Q=Q_1`. The scan therefore does not reopen `l=1`, and its `Q=Q_1` crossover is not a boundary for the actual `l>=2` branch.

2. **A nonempty relaxation is not a surviving seller.** The scripts check selected scalar inequalities with `C_1` fixed at `5/4` and `K` chosen from three values. They do not construct seller masses, costs, a buyer tree, or an attaining pair; they do not enforce the definitions `Q_1=q/F_1`, `Q=q/F_l`, `C_1=1/F_1`, `C=1/F_l`, the raw block identification, the live-count exclusions, or the full stationarity identities. They also do not check the strict relation `C_1>=C>5/4` as stated in `INACTIVE_BYPASS`; indeed, fixing `C_1=5/4` is incompatible with that relation as written. Positive margins might permit an upward perturbation of `C_1` in a purely algebraic relaxation, but that is still not a seller witness. The supported conclusion is only “these selected inequalities do not self-contradict at these relaxed points,” not “R2 is a nonempty logical case” or “the full fixed-R method cannot exclude it.”

3. **The universal wording exceeds the scalar proof.** The polynomial argument above concerns C2's particular substitution `Q=Q_1`, `K=91/20`, and `C_1=5/4`. It does not prove joint satisfiability of all derived conditions for every actual `Q_1>Q_1*`, every `Q<Q_1`, or the tighter `k=8` odds bound used elsewhere in wave3. C2 §7.4 itself calls `Q_1*` method-relative and says tighter bounds shift it; that acknowledgment is incompatible with using the number as a fixed divider of actual remaining seller cases. Continuity and a negative value at `Q_1=0.99` also do not prove that an obstruction “would shrink but not disappear” after the bounds are tightened.

4. **Grid terminology is imprecise.** The representative table in `c2_crossover.py` uses `b=j/1000`, which is a decimal grid, not a dyadic grid. The `163,940` count is a count of `(Q_1,b,Q,K)` tuples, not a count of distinct `(Q_1,b)` pairs or a continuous-region measure. These are secondary issues, but they further limit the weight of the numerical table.

Accordingly, the crossover may be retained only as a statement about an explicitly named scalar relaxation. It cannot be used to challenge `WEIGHTED_PENALTY`, to revive an `l=1` bypass, or to assert an actual surviving R2 region.

## 5. Required disposition of C2's claims

The following corrections are needed in C2 (I have not edited C2 itself):

- Withdraw the R1/R2 table as a partition of exactly-one-inactive `k=8` cases. State the raw strict/tied/bypass split and the `l>=2` consequence of `LIVE_BLOCK` instead.
- If all cited live-count results are accepted, identify the remaining inactive attaining branch as `l=2`, five live positions, with later raw ties still allowed; otherwise list the less sharp alternatives in §2.1 above.
- Replace the §4 “structural obstruction” with the raw/aligned coordinate distinction. The genuine new difficulty for `l=2` is the three-atom inactive prefix and the changed shading/alignment estimates.
- Reframe §3 and §7's crossover discussion as a limited scalar-relaxation observation. Delete the inference that `Q_1*` defines actual remaining seller cases or that a nonempty actual R2 region has been exhibited.
- Reconsider the §5 critique of B1: under `JOINT_GAIN`, B1's `(j,r)=(2,5)` target is precisely the remaining inactive branch, while C2's `(1,6)` transfer map is not that post-exclusion case.

## 6. Reservations and verification scope

I replayed C2's two crossover/region scripts and independently checked the scalar polynomial and scan counts. I did not run the approximately 5.5-billion-control cone construction, re-prove seller attainment, or replay all upstream wave3 interval checkers. Existing reservations in `LIVE_REVIEW.md` and `WEIGHTED_REVIEW.md` (including the tied-premise question O1) remain transitive dependencies of the conditional case split. Those reservations do not affect the central raw-versus-aligned objection or the conclusion that C2's displayed R1/R2/crossover reasoning is not a valid proof of its stated claims.
