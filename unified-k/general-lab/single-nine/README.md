# Single inactive positive rank at k=9

## Result and scope

The three `wave3/teamB_localization` checkers were adapted to nine costs with
one inactive positive rank. There are then eight positive ranks, rank 1 is
inactive, and the live suffix has

\[
 N=k-2=7
\]

hazards. Every adapted checker uses the outward upper odds cap

\[
 K_+=\frac{448146}{100000}=4.48146.
\]

**All padded and one-ulp directed replays pass.** Conditional on the same
attainment, `INACTIVE_BYPASS`/`INACTIVE_STATIONARY`, `LIVE_BLOCK`, and
tree-stationarity hypotheses as the parent notes, the strict/shared/bypass
trichotomy below excludes the exactly-one-inactive branch \(l=1\) at k=9.
This is not yet full activation: \(l=2\) and the fully active branch \(l=0\)
are separate, and no sharp \(\gamma_9\) follows.

The cap is cap-conditional, not an identification of the actual nine-cost
odds. The underlying feasible witness, attainment, strict decrease, and tree
stationarity arguments are cited dependencies, not re-proved here.

## Executed results

Apple clang 21.0.0, arm64, one process at a time, with
`-std=c++17 -O3 -ffp-contract=off -fno-fast-math`:

| Checker | Closed t cover | Padded | `nextafter` directed |
| --- | --- | ---: | ---: |
| [verify_strict.cpp](verify_strict.cpp) | \([7/32,9/16]\) | `PASS 296035` | `PASS 296035` |
| [verify_shared.cpp](verify_shared.cpp) | \([7/32,45/128]\cup[13/32,9/16]\) | `PASS 250356` | `PASS 250356` |
| [verify_weighted.cpp](verify_weighted.cpp) | \([45/128,13/32]\) | `PASS 28133675` | `PASS 28133675` |

The shared count is the cumulative count for its two outer intervals in one
process. Counts are observed platform-specific recursion counts, not
cross-platform constants. The six corresponding files in [logs/](logs/)
contain no `UNRESOLVED` line. The exact scalar penalty regression also returned
`PASS 16384` ([logs/penalty.log](logs/penalty.log)).

Directed mode compiles the same source with `-DDIRECTED_REPLAY`, replacing each
padded `lo`/`hi` by one `nextafter` toward \(-\infty\)/\(+\infty\), respectively.
It is a replay of the interval arithmetic, not an exact-rational or Lean proof.

## Exact coverage and missing ranges

The inherited actual range \(9/40<t<14/25\) is strictly inside the computed
box \([7/32,9/16]\). The shared and weighted intervals tile that whole closed
box, with overlap at both endpoints \(45/128\) and \(13/32\); strict
independently covers the whole box. Thus:

* **Missing computational t ranges: none** inside \([7/32,9/16]\).
* **Missing computational boxes in the other declared coordinates: none.**
* No conclusion is made for a point outside the inherited actual ranges merely
  because the computed boxes are larger.

| Coordinate | Computed closed box | Reviewed actual containment |
| --- | --- | --- |
| \(t\) | \([7/32,9/16]\) | \((9/40,14/25)\) |
| \(c\) | \([1/256,1/8]\) | \((1/200,3/25)\) |
| \(u\) | \([0,17/64]\) | \([0,13/50)\) |
| \(H\) | \([1,128]\) | \(H>1\), \(H<K_+^2/(2(9/40))=44.629963848<128\) |
| \(yy\) | \([0,3]\) | \(0\le yy\le K_+(9/16)=2.52082125<3\) |

The older, wider t and coordinate boxes were deliberately retained. A lower
cap could support narrower upstream ranges, but no such narrower range was
assumed or needed.

**Remaining mathematical ranges, not computational failures:** no numerical
subrange of the \(l=2\) branch was searched; the separate \(l=0\) fully active
reduction, arbitrary non-attaining sellers, and the diagonal exterior
\(0.090<a_8<0.248\) also remain outside this experiment. In particular, this
folder does not close the full-activation premise by itself.
If a future source edit causes a width-guard stop, the modified diagnostic
prints both endpoints of every coordinate in 17-digit decimal and hexadecimal
float form, plus the node count and selected split coordinate. No such missing
box occurred in the recorded runs.

## Proof of every changed mathematical constant

[verify_constants.py](verify_constants.py) checks the exact arithmetic below
and reconstructs each adapted C++ file from its reviewed parent using only the
approved replacements. A byte comparison then fails on any hidden code or
constant change. The parent hashes are the hashes recorded in
`STRICT_REVIEW.md`, `SHARED_REVIEW.md`, and `WEIGHTED_REVIEW.md`.

### 1. Odds cap in all three checkers

The pinned values from `general-lab/drop-nine/README.md` give the exact chain

\[
 \frac{U_9^{\rm new}}{1-U_9^{\rm new}}
 <K_{\rm w,9}<K_+<\frac{568}{125}<\frac{91}{20},
\]

with

\[
 K_+-K_{\rm w,9}=\frac{8629309333}{10^{16}},\qquad
 \frac{91}{20}-K_+=\frac{3427}{50000},\qquad
 \frac{568}{125}-K_+=\frac{3127}{50000}.
\]

The script also checks the older witness ratio below \(K_+\), the transforms
\(K_+/(1+K_+)=224073/274073\) and \(1/(1+K_+)=50000/274073>1/8\), and the
resulting box margins. It does not re-run the witness tree.

The parent reviews enumerated the one-sided roles of the old upper cap.
Changing the numerical upper cap to \(K_+\) preserves those roles because the
actual odds still satisfy \(K<K_+\): uses in lower-bound denominators remain
lower bounds, and uses in upper-bound numerators remain upper bounds. For the
weighted deep term, \(B+\delta T-uy=KG\ge0\), so division by the larger
\(K_+\) still gives a lower bound on \(G\). No sign direction was reversed.

Cap-dependent parent constants remain conservative:

\[
 uy\le\frac{13}{50}K_+\frac{14}{25}
 =\frac{20390643}{31250000}=0.652500576<1,
\]
\[
 \frac{(9/40)^2}{2K_+}=\frac{375}{66392}>
 \frac1{200},\qquad
 \frac{K_+^2}{2(9/40)}<128,\qquad K_+\frac9{16}<3.
\]

The degree-ten exponential tail bound on \([0,9/16]\) is unchanged:

\[
 \frac{(9/16)^{11}}{11!\,(1-(9/16)/12)}
 =\frac{387420489}{8263049785062195200}
 \approx4.68859\times10^{-11}<10^{-9}.
\]

### 2. STRICT_RECORD: cap only; no hidden N constant

`STRICT_RECORD` and `verify_strict.cpp` are count-free given an upper odds cap.
Their gain integral is a valid upper bound for any finite suffix count, so the
reviewed \(k\ge8\) argument already includes \(N=7\). No finite-N correction
was inserted; adding one would be a different strengthening, not a required
constant substitution. The only mathematical source change is
`I(91)/20` to `I(448146)/100000`.

### 3. SHARED_RECORD: all five finite-count dependencies

For \(N=7\), AM–GM and the alternating exponential series give

\[
 S\le N(1-e^{-t/N})\le L_N
 =t-\frac{t^2}{2N}+\frac{t^3}{6N^2}
 =t-\frac{t^2}{14}+\frac{t^3}{294}.
\]

Every later alternating-term ratio is at most \(t/(4N)\le9/448<1\) on the
outer box, so truncation after the positive cubic term is an upper bound.
The initial \(\delta\) correction uses exactly \(t-L_N\).

The other code expressions through `N` specialize as follows:

| Quantity | General form | N=7 value |
| --- | --- | --- |
| Pair-product gain \(\alpha\) | \((N-2)/(N-1)\) | \(5/6\) |
| Second G coefficient | \((N-2)/(4N)\) | \(5/28\) |
| First-level denominator pair term | \((N-1)/(2N)\) | \(3/7\) |
| Left-rectangle correction | \(I^2/(2N)\) | \(I^2/14\) |
| AM–GM/rectangle count | \(N\) | \(7\) |

These are respectively the L/AM–GM bound, two finite G uses, the RECORD_CAP
denominator, the left-rectangle Cauchy correction, and the hazard count flagged
in `SHARED_REVIEW` §7.5. The script additionally runs 1500 seeded exact-rational
falsification trials of the pair and finite-gain inequalities; those trials are
diagnostics, while the formulas above are the proof.

### 4. WEIGHTED_PENALTY: N, c₇, D₇, and the tie square

The weighted checker inherits every N=7 change above. Its finite third-symmetric
sum bound uses

\[
 h_n=\frac{n-2}{2(n-1)},\qquad
 c_n=\frac{h_n^2}{4(h_n-c_{n-1})},\quad c_2=0,
\]
\[
 c_3=\frac1{16},\ c_4=\frac4{39},\ c_5=\frac{351}{2720},\
 c_6=\frac{544}{3685},\ 
 \boxed{c_7=\frac{92125}{571056}}.
\]

All recurrence denominators are positive and \(c_n\le h_n/2\) through n=7.
Maclaurin's bound gives

\[
 \boxed{D_7=\frac{\binom73}{7^3}=\frac{35}{343}=\frac5{49}}.
\]

Accordingly `coeff` changed from `544/3685` to `92125/571056`, and `triple`
from `20/216` to `35/343` in
\(G\le L+c_ND_NL^3/(c_NR+D_NL)\).

The tie completed square also remains valid at N=7. On the central interval,

\[
 e^{-t/N}\ge1-\frac tN\ge1-\frac{13/32}{7}
 =\frac{211}{224}>\frac9{10}.
\]

Thus the parent’s 9/10 exponential floor is still proved, rather than carried
over numerically. With \(A=9N/[20(N-1)]=21/40\),

\[
 \frac1{4A}=\frac{10}{21}=\frac{5(N-1)}{9N},
\]

which is exactly the negative quadratic coefficient in `bonus`. The optional
lambda cap \(a/(N-1)\) becomes \(a/6\) through the same source expression.
The exact-deficit minorant itself is N-independent and is rechecked by
[verify_penalty.py](verify_penalty.py).

### 5. Non-mathematical source changes

The only other edits are the selectable directed-rounding block and full-box
unresolved diagnostics. `verify_constants.py` includes these edits in its
byte-exact reconstruction, so they cannot conceal an additional mathematical
change. Adapted SHA-256 values at the recorded runs:

* strict: `299f165892f744ae5fccb563a7c8f6065e3e87330ebda759a62d491523f04465`
* shared: `02f0f40e135a8627dbc2ac470f3794c9cb625d1b2da331181fc258497a17c2c5`
* weighted: `9a12e73dc30fc1f1f2dc5f997ef94dbf5876166aa1c40188a2231bb938702ba9`

## Why the three covers exclude l=1

Let \(Y_i\) be the raw normalized high profits used by the parent notes.
`LIVE_BLOCK` identifies the inactive ranks with the first raw record block.

| Raw relation | Consequence | Disposition |
| --- | --- | --- |
| \(Y_1>\max_{i>1}Y_i\) | Strict first record, \(l=1\) | Excluded by adapted STRICT over the full t box |
| \(Y_1=\max_{i>1}Y_i\) | Shared maximum, \(l=1\) | Outer t ranges excluded by SHARED; central range by WEIGHTED |
| \(Y_1<\max_{i>1}Y_i\) | First record block ends at \(l\ge2\) | Not the single-inactive branch |

The weighted central run needs the first-suffix-child tie premise. The
direct [tie proof in Finding 1](AUDIT.md#finding-1-the-weighted-tie-citation-is-under-scoped-although-the-needed-lemma-is-true) applies without full activation. In particular,
the first block is \(\{1\}\); the second starts at rank 2 and ends at some
\(l^*\) with \(Y_{l^*}=Y_1\). Its cutoff is exactly

\[
 1-\frac{qY_{l^*}}{F_1}=1-P_1Y_{l^*}=1-P_1Y_1=c_1,
\]

and, with ordered costs, \(E(c_1)=qc_1\), hence
\(E(c_1)/(qY_1)=c_1/Y_1=R\). This holds even when \(Y_2<Y_1=Y_3\).

[verify_case_split.py](verify_case_split.py) exhaustively checks 2059 shared,
128 strict, and 2059 bypass exact-rational raw-profit patterns at eight positive
ranks, including the cutoff identity. These finite patterns are regression
checks, not a replacement for the analytic block proof or its hypotheses.

## Reproduction

From this directory:

```sh
bash replay.sh                 # light exact checks, then all 3 x 2 C++ runs
bash replay.sh strict shared  # optional subset
```

The driver writes only beside itself: binaries in `build/` and logs in `logs/`.
The light checks can be run separately:

```sh
python3 -B verify_constants.py
python3 -B verify_case_split.py
python3 -B verify_penalty.py
```

Arithmetic reproduction assumes IEEE binary64, round-to-nearest, no fast math,
and no floating contraction. Directed mode additionally requires gradual
underflow/no FTZ or DAZ for its one-ulp outward steps. The recorded host run
completed successfully, but these scripts do not independently certify the
host’s DAZ/FTZ control state.
