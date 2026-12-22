# Independent audit of `COMPOSITION_110.md` and `drop-110/`

## Verdict

The **numerical drop-110 artifact reproduces**: a fresh Apple clang 21.0.0 build, run one slice at a time, returned all 30 PASS lines with exactly **6,601,778 outer nodes** and no guard trip. The exact cap, the current 29-bounded-windows-plus-tail cap table, the box seams, and the final diagonal telescoping algebra are consistent with the stated conditional argument.

The **end-to-end staircase conclusion is not independently closed**. The first genuine mathematical gap is the analytic ORDER_ROWS/ORDER_SPLIT transfer at the attained odds, in particular the uniformly positive right-hand side needed to exclude every first strict drop. ORDER_ROWS explicitly says that uniform positivity is open, and ORDER_SPLIT and ACTIVE_REDUCTION explicitly leave analytic/implementation review outstanding. The interval PASS lines do not prove those analytic premises. This is a proof gap, not a counterexample found by this audit.

There is also a separate reproducibility failure: the archived `drop-110/replay.py` has a stale SHA-256 pin for the corrected activation-bridge verifier and stops before its rebuild phase. The fresh manual rebuild/replay below therefore does not make the archived wrapper pass as shipped.

## 1. Independent rebuild and replay

The audited source is `../drop-110/verify_order_split_drop_110.cpp`, SHA-256
`c50862312c8a77d5bb141b3dc1083e92481b4d061b0817a523231a72b3df3bb2`.
I compiled it with

```sh
g++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off \
  verify_order_split_drop_110.cpp -o /tmp/drop110-independent-audit
```

and ran slices `0` through `29` sequentially, checking every process exit status and every PASS line. The compiler was Apple clang 21.0.0. The resulting counts were:

```text
PASS 0 5141423       PASS 1 805779       PASS 2 293543
PASS 3 132225        PASS 4 37053        PASS 5 43081
PASS 6 43797         PASS 7 33169        PASS 8 30053
PASS 9 18605         PASS 10 8359        PASS 11 4709
PASS 12 2897         PASS 13 1321        PASS 14 1121
PASS 15 1021         PASS 16 955         PASS 17 459
PASS 18 427          PASS 19 311         PASS 20 277
PASS 21 249          PASS 22 249         PASS 23 121
PASS 24 103          PASS 25 103         PASS 26 95
PASS 27 91           PASS 28 91          PASS 29 91
TOTAL 6601778
```

Thus the recorded count in `../drop-110/TRANSCRIPT.md` is reproduced exactly, including the four formerly missing slices 7–10. No `stop` line, width/node guard trip, abort, or nonzero slice exit occurred in the fresh run. This is a replay of the directed C++ computation, not an independent proof of its analytic input.

The archived wrapper was also attempted:

```sh
python3 -B ../drop-110/replay.py --archive-only
```

It passed source integrity and the binary64 cap mirror, then failed in Part 3 with:

```text
AssertionError: pinned file changed: .../activation-bridge/verify_activation_bridge.py
```

The pin in `../drop-110/replay.py:80` is
`c0670f441e183005cd4fc3141509713fcea2f63042b03d90968d5ec0bf726287`, whereas the current file hashes to
`00ddbfde8e4ee6dfe7cf477959134f549953c607677c60105e9a825e06a7f54d`.
The current activation verifier itself was run with Python 3.11 and passed all 30 rows. Rerunning the drop-110 cap-chain function with only the hash value updated in memory also passed; no source file was edited for that check. Consequently, the current cap evidence is consistent, but the archived replay is not currently self-contained or reproducible without refreshing its pin.

## 2. Odds, cap direction, positivity, and seams

### Odds chain

The current activation table has **30 total rows: 29 bounded rows covering 110–6000 and one `6001+` tail row**. This agrees with `../activation-bridge/README.md:87`; the older “31 windows” wording in other prose is not used here. Every row has its chord witness at `m=k_lo-1`, and every replayed excess is positive. Since `K=gamma/(1-gamma)` is increasing in `gamma`, ADJACENT's strict decrease of `gamma_k` gives strict decrease of the actual odds `K_k`. Conditional on the chord-witness semantics and the inherited activation certificates, the direction is therefore

```text
K_k <= K_{k_lo} < A_lo + delta_w <= cap_w <= 4071/1000 < K_binary,
```

for every `k>=110`. The lower base is `A_lo=4.037878172045...`; the maximum window cap is exactly `4071/1000`, and the tightest replayed cap margin is positive (about `4.44086e-5`). The binary64 initializer is `4.07100000000000150635...`, bits `0x401048b439581064`, so it encloses the rational cap upward rather than rounding it down.

This is an **upper-cap transfer**, not an identification of the unknown actual `K_k`. The analytic variations must first be stated at the attained `K`; only then may the directed cover replace `K` by a conservative upper bound.

### Cap uses and positivity

The source inventory contains one initializer and 23 cap uses (with `kl.l>k.h` occurring twice). I checked the sensitive directions against the identities rather than treating the syntactic inventory as a proof:

* `c<=C`, `d<=delta`, `g>=G`, and `H>=0` give
  `kl=(c+dH)/g <= (C+delta H)/G=K`, so `kl>k` is a valid rejection.
* Positive products such as `KG<=k*g` and `delta<K*r<=k*r` use the cap upward. Divisions by `k` or `k+1` are used as lower bounds only with nonnegative numerators.
* The ORDER_SPLIT terms are grouped before replacing `K` by the cap. For the grouped numerator, the stated chamber gives `0<=b<1`, `0<=y<=1`, `H>=0`, and `1+r+a>=1`, hence
  `(1+r+a)(1+H)/(1-b)-yH >= (1+H)-H = 1`.
  Thus division by an upper cap is conservative; replacing the terms independently without this positivity argument would not be justified.
* Strict activation gives `d=delta/K<r<V` at a first drop, so the normalized `N=1-d/V` is positive. The other denominator guards (`1-u`, `1-b`, `D+gap`, and the logarithm arguments) are consistent with the stated chamber and the fail-closed interval division.

I found no cap use requiring `k<=K`, and no positivity counterexample in the checked cap-dependent paths. This conclusion is conditional on the inherited FIRST_GLOBAL/TOP_FLOOR/FULL_ORDER inequalities that supply `c,d,g,al` and the chamber.

### Count freedom

`inv7`, `inv8`, and `powp` are absent. The retained bounds are the one- and two-floor inequalities

```text
1/q >= exp(A-u)/(1-u),
1/q >= exp(A-u-b)/((1-u)(1-b)).
```

They follow from `-log(1-a)>=a`; each expression is nondecreasing in the total hazard and in each floored coordinate, so lower endpoints are conservative. At `k>=110`, `m=k-1>=109`, and the positive prefix chamber forces `j>=2`, so the two floored coordinates are distinct. No hazard-count-dependent water-level bound remains. The single equal-coordinate vector checked in replay Part 5 is only an illustration; the general inequality, not that one vector, is the soundness argument.

### Box and slice seams

Under the binary64 cap, the replayed exact checks give `1/(K+1)=0.197199763360...>1/8`, `H<=2K(K+1)<41.288082<128`, and `A<log(1+K)<2`; the inherited `r<4` bound remains valid. Slice 0 is below the a priori feasible A-floor but is nevertheless covered. The 30 A intervals are dyadic and contiguous from `1/8` to `2`; outer and inner subdivisions share their computed midpoint. An unresolved interval at tolerance returns `false` to the outer recursion rather than certifying the box, and the width/node guards exit nonzero. I found no slice seam or fail-open tolerance path in the fresh run.

The chamber regimes also line up: TOP_FLOOR and FULL_ORDER use the weaker inherited cap `91/20`; SPLIT_JOINT's `(4.36,infinity)` entry is an upper-odds regime for `k>=13`, and the actual `k>=110` odds are below `4.071<4.36<91/20`.

The current tail substitution was replayed separately with `python3.11 -B ../activation-bridge/verify_tail.py`: all nine length checks and all nine startup bands passed, including the `[48,54]` count `28477`. The old activation README's pre-update 6001 seam is historical in light of `TAIL.md` and `AUDIT_TAIL.md`; it is not reported here as a current gap. No comprehensive rerun of the other activation-window integral certificates was performed.

## 3. Analytic ORDER_ROWS/ORDER_SPLIT check

The following existing read-only replays passed:

```text
verify_order_rows.py   PASS 1792
verify_order_margin.py PASS zero and positive covariance loss 1195 204
verify_order_bridge.py ALL CHECKS PASSED
```

I also ran exact rational falsification checks at interpolated high equality (`S_raw=1`) on 214 ordered first-drop profiles with the required chamber and positive raw slopes; none violated the ORDER_ROWS scalar lower bound. A separate 85-case diagonal check confirmed `S_raw=1`, `1-S_raw=B_k-KL_k`, `L_k>0`, and `K=B_k/L_k`. These are useful finite checks, not uniform proofs.

The blocking distinction is explicit in the sources:

* `../../wave3/teamB_localization/ORDER_ROWS.md:49-51` derives the sign condition and then states **“Uniform positivity is open.”** That sentence predates ORDER_SPLIT; the later note attempts to answer it with additional scalar bounds and the interval cover.
* `../../wave3/teamB_localization/ORDER_SPLIT.md:195-197` limits the result to the stated dependencies and interval protocol and says **“Independent review of this step remains outstanding.”**
* `../../wave3/teamB_localization/ACTIVE_REDUCTION.md:8-9` repeats that analytic and implementation review is outstanding, and `../COMPOSITION_110.md:21-22` still lists the analytic first-drop transfer as an outstanding check.

The later joint-bound clarification is not itself an error: for `0<=c<=1`, `e0<=min(m,W0)`, and `W0<=w`, the monotone function `W-c(W-m)_+` gives `W0-c(W0-e0)<=w-c(w-m)_+`. This repairs the older HYBRID_BOX review objection to the similar `pos(w-m)` term. Likewise, the current FIRST_GLOBAL-derived code uses the corrected `A.h` and `H.l` endpoints. These current-source checks are why those historical objections are not reported as new gaps.

`verify_order_rows.py` checks algebraic identities on one finite rational family; it does not prove uniform positivity. `verify_order_margin.py` checks seeded finite examples; it does not close the general analytic derivation. Accordingly, the 30 numerical PASS lines cannot by themselves supply the missing analytic transfer at actual `K`. The later ORDER_SPLIT argument may be a route to closing it, but the cited package does not record a completed independent uniform proof, and this audit did not construct one.

## 4. Staircase conclusion

Conditional on full activation, FULL_ORDER's ordered raw increase/envelope identification, high equality, and the first-drop exclusion, the final algebra is sound:

1. Equal positive profits give `Y_i=Y_1=x` and `s=1-x`. Full activation gives `s>0` (otherwise the first high branch is inactive), and `c_1<1` gives `s<1`.
2. With `a_i=f_i/F_i` and `P_i=q/F_i`, the seller has the diagonal coordinates `c_i=1-P_i x`, with every `a_i` in `(0,1)`.
3. Every descendant lies on the increasing prefix, so the tight canonical high score equals the raw score. DIAGONAL_TELESCOPING gives
   `0=1-S_raw=B_k-KL_k`, with `L_k>0` on the open diagonal domain.
4. Hence `K=B_k/L_k>=K_D^(k)`. The feasible staircase theorem gives `gamma_k<=tau_D^(k)`, equivalently `K<=K_D^(k)`. The two inequalities yield `gamma_k=tau_D^(k)`.

This does not compute an individual minimizing `(a,s)` and does not identify arbitrary tie-rule minimizers. Those disclaimers in `COMPOSITION_110.md` are appropriate.

## 5. Objections and the first genuine gap

1. **Blocking mathematical gap — analytic first-drop transfer.** Uniform positivity of ORDER_ROWS(2), and the complete ORDER_SPLIT derivation/implementation review at the attained odds, remain unproved in the cited sources. This is the first genuine mathematical gap after the explicitly assumed activation and FULL_ORDER premises. If `COMPOSITION_110.md:6-7` is intended to assume that entire transfer as a hypothesis, the remaining conditional implication is coherent; the cover and finite replays do not independently discharge that hypothesis.
2. **Replay integrity.** The activation verifier hash pin is stale, so the archived `replay.py` fails before rebuilding. Refresh the pin only after reviewing the corrected 29-plus-tail source, then rerun the complete wrapper.
3. **Inherited computation scope.** The other activation-window million-box integral certificates were not comprehensively replayed here. They remain explicit assumptions of the composition, not results established by this audit.
4. **Driver fail-closed behavior.** `../drop-110/run_cover.sh:6-33` uses `set -u` but not `set -e` and records `NO-PASS` without returning a failing status. A driver invocation can therefore exit successfully despite a failed slice. The fresh audit loop checked statuses explicitly; the driver should nevertheless be made fail-closed.
5. **Documentation and evidence precision.** The activation prose retains historical count wording in places, and replay Part 5's one-vector mirror is not a universal count-freedom proof. These do not change the current 29-plus-tail table or the general exponential inequality, but they should not be cited as stronger evidence than they are.

## Bottom line

The cap-4.071, count-free, 30-slice/6,601,778-node computation is independently reproduced, and I found no cap-direction, slice-seam, or final telescoping error. The first genuine unclosed mathematical step is the analytic ORDER_ROWS/ORDER_SPLIT transfer and its uniform positivity at actual attained odds. Until that step and the explicitly inherited certificates are closed, `COMPOSITION_110.md` supports a conditional reduction, not an unconditional proof of `gamma_k=tau_D^(k)` for every `k>=110`.
