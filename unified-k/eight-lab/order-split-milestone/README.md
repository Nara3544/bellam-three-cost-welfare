# An eight-cost reduction to equal high-buyer profits

**Result, conditional on the pinned proof chain.** In the adverse-tie buyer-offering model, suppose the eight-cost worst-case ratio is strictly below
\[
 \tau=\frac{204903}{250000}=0.819612,\qquad K_\tau=\frac{\tau}{1-\tau}=\frac{204903}{45097}.
\]
Then the contradiction search can be restricted to an attaining seller in the equal-high-profit staircase family. This is a structural reduction, **not a proof that \(\gamma_8\ge\tau\)**. It does not determine \(\gamma_8\), prove uniqueness or cover all ties for the fixed-instance reduction. A global lower bound over the remaining equal-profit family is a separate obligation.

## What was checked

- **Inactive branches:** the [dependency manifest](DEPENDENCY_MANIFEST.md) gives the branch split at the actual attaining odds \(K_*=\gamma_8/(1-\gamma_8)\), not a transport of stationarity to \(K_\tau\). Exactly one inactive branch is an attaining-seller-only exclusion. Two or more use a fixed-cap envelope with a strict debit below that cap. See the [independent inactive-branch audit](INACTIVE_AUDIT.md) for what was newly replayed versus inherited.
- **Fully active branch:** the pinned FULL_ORDER argument produces nonincreasing high profits and an increasing raw score through the last relevant cutoff \(U_m=c_{m-1}\). If there is any unequal profit, the first strict drop yields necessary scalar inequalities. The [derivation](FIRST_DROP.md) makes the inequalities and the preceding dependency repairs explicit. The new directed cover excludes this conjunction for the eight-cost milestone, with at most seven positive hazards. The [independent audit](INDEPENDENT_AUDIT.md) checks the endpoint arithmetic and the scope of the analytical transfer. Bounds used for earlier steps have their own verification protocols.

## Replay

The [archived stdout](TRANSCRIPT.md) is from the **same bit-directed C++ source** in two disjoint, successful batches, covering slices 0 through 29 and totaling **10,169,090 outer recursion nodes**, including the outer internal nodes. It does not count the nested interval tests. No padded or experimental log variant contributes to this total. The source checks directed interval inequalities using IEEE binary64 endpoint enclosures; the log constants and Taylor tail are bounded by exact rationals. This is not an all-rational execution or an end-to-end formalization of the proof.

```sh
python3 -B replay_order_split_milestone.py --archive-only
python3 -B replay_order_split_milestone.py --jobs 2 --slices 16 29
python3 -B replay_order_split_milestone.py --jobs 2
```

The first command checks the source and transcript bytes, the exact log constants and all slice totals, without running any interval cover. A run selected by slice prints `PARTIAL` unless all 30 slices are present. A complete arithmetic replay prints `FULL 30 10169090` only after all individual successful exit codes, slice identifiers and expected node counts have been checked. Some slices are expensive. The finalized convenience wrapper was checked in archive mode and against malformed/failed subprocess responses; the original full arithmetic record is the two batches in the transcript, not a claimed execution of this wrapper.

Reference platform: x86-64 Linux, Debian GCC 14.2.0, SSE2 scalar binary64, `FLT_EVAL_METHOD=0`, round-to-nearest, gradual underflow with subnormals retained on input and output, no contraction, no fast math. Source SHA-256: `8d9d3e4bfe5357bc96a3e94720e61d26fc20300579f2bea15d9a35db720873bd`. Wrapper SHA-256: `28962c20493f415035ef88959ec6b75c3e9a19f65ae8858ecf1f3a4526a3bdc7`.
