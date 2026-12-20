# MAP_R5 — rigorous coordinate map: physical l=2 five-live sellers → C1 r=5 polynomial cube

**Scope.** discharges the action item of [C1.md §7.4](C1.md) (B1 objection #3): the
coordinate map from the physical l=2 five-live attaining-seller family into the
certified cube `(a_1..a_5, s, ρ_1..ρ_4, h) ∈ [0,1]^11` of the C1 eight-cost
INACTIVE-MULTIPLE polynomial at `(j, r) = (2, 5)`, `K_+ = 454362/100000`, is now
derived, implemented, and verified in exact rational arithmetic. The map follows
[six-cost/INACTIVE.md §1](../../six-cost/INACTIVE.md) (block grouping by first
maximizer, downward alignment, `a_i = f_{j+i}/F(c_{j+i})`, `s = θ_{j+1}(1)`,
`h = w/s`, ratios `Y_{i+1}/Y_i`) specialized to `k = 8`, `j = 2`, `r = 5`.

**Context.** `coverage_r5.py` now reports `missing 0`: per [HALVES.md](HALVES.md)
("Completed combination") the recorded STREAM/HALVES computations establish
nonnegativity of the C1 polynomial on the entire closed 11-dimensional cube at
`454362/100000`. That note also states: *"The physical reduction is a separate
obligation."* This note discharges the coordinate-map part of that obligation.
C1 §7.1 proves fixed-cap coefficient domination. Section 10 gives the
conditioning argument, the proof that the three computations cover the cube,
and the replay command. Section 11 extends the map to all high tests with
at least two inactive positive ranks.

**Result.** Every physical l=2 five-live configuration maps to a point of
`[0,1]^11` (in fact of `(0,1)^5 × (0,1) × (0,1]^4 × (0,1)`), and at the mapped
point the C1 polynomial equals condition (4) of six-cost §3 times the positive
factor `v t² M' Π D_i`. Hence the recorded cube certificate implies condition
(4) ≥ 0 at every mapped physical point, which implies the high test `S ≤ 1`.
B1's best exact candidate (`b1_verify_results.json`, `S = 0.9452859665157483`)
maps inside the cube with polynomial value `> 0`, condition (4) `≈ 2.55·10⁻² > 0`,
and the full envelope chain `S ≤ Bound = 1 − (4) ≈ 0.9744566608 ≤ 1` verified
exactly. All checks are exact (`fractions.Fraction`, zero floats); see §7.

---

## 1. Notation correspondence

Physical seller (canonical_k conventions, `unified-k/breaker/canonical_k.py`):
costs `0 = c_0 < c_1 < … < c_7 < 1`, masses `f_i > 0`, CDF `F_i`, hazards
`a^ck_i ∈ (0,1)`, `P^ck_0 = 1`, `P^ck_i = Π_{j≤i}(1−a^ck_j)`, `q_ck = P^ck_7 = f_0`,
`F_i = q_ck/P^ck_i`, `f_i = q_ck a^ck_i/P^ck_i`, rescaled profits
`Y^ck_i = (1−c_i)/P^ck_i > 0` so `c_i = 1 − P^ck_i Y^ck_i`, mean
`M = 1 − q_ck(1 + Σ a^ck_i Y^ck_i)`, `d = M/q_ck`. High buyer `v = 1`;
`F(c_i)(1−c_i) = q_ck Y^ck_i`, so **first-maximizer grouping of `F(c_i)(1−c_i)`
is first-maximizer grouping of `Y^ck_i`**. Adverse-tie missed-cost thresholds
`θ_i(1)` are computed exactly by `canonical_k.exact_theta_at`.

| six-cost INACTIVE §1 (k=8, j=2, r=5) | physical (canonical_k) | note |
|---|---|---|
| `q = F(c_j)` | `q_IN = F_2 = q_ck/P^ck_2` | prefix CDF at `c_2` |
| `w = Σ_{i≤j} f_i c_i / q` | `w = (f_1c_1 + f_2c_2)/F_2` | prefix conditional mean (`f_0c_0 = 0`) |
| `s = θ_{j+1}(1)` | `s = θ_3(1) = 1 − P^ck_2·Y^ck_{m*}` | `m*` = first maximizer of `Y^ck` among `i ≥ 3` |
| `h = w/s`, `A = 1−h` | same | `h ∈ (0,1)` (§3) |
| `a_i = f_{j+i}/F(c_{j+i})` | `a_i = a^ck_{2+i}` | hazards preserved exactly |
| `P_i = Π_{l≤i}(1−a_l)`, `P_r = q` | `P^IN_i = P^ck_{2+i}/P^ck_2`, `P^IN_5 = F_2` | verified exactly |
| `qY_i` = selected-node profit of block containing `j+i` | `Y^IN_i = P^ck_2·Y^ck_{sel(2+i)}` | `sel(o)` = last index of `o`'s block; `Y^IN_1 = 1−s` |
| ratios `Y_{i+1}/Y_i` | `ρ_i = Y^IN_{i+1}/Y^IN_i ∈ (0,1]` | cube axes 7–10 |
| `U_i = 1−P_{i−1}Y_i` | `U_i = 1 − P^ck_{1+i}·Y^ck_{sel(2+i)}` | `≥ θ_{2+i}(1)`, equality iff block start |
| `C_i = 1−P_iY_i` (aligned price) | `C_i = 1 − P^ck_{2+i}·Y^ck_{sel(2+i)} ≤ c_{2+i}` | strictly increasing, `C_1 > s` |
| `W_i = a_iY_i`, `S_i = Σ_{l<i}W_l`, `S = ΣW_i` | same on `Y^IN` | |
| `M' = 1−q(1+S−w)` | aligned-seller mean | `M' ≤ M`, `M' > 0` |
| `D_i = 1−Y_i+S_i−w`, `G_i = S_i−Y_i+P_{i−1}Y_i` | same on `Y^IN` | `D_i ≥ s−w > 0` |

Cube point (build order of `c1_probe_build.build_k8(5)`):
`(a_1,…,a_5, s, ρ_1,…,ρ_4, h)` — 11 coordinates.

## 2. The map, with derivation

Input: exact `(a^ck_1..a^ck_7, Y^ck_1..Y^ck_7)` whose high-buyer inactive prefix
at the actual odds `K` is exactly `{c_1, c_2}` (`n_K(θ_1(1)) = n_K(θ_2(1)) = 0`)
with `c_3..c_7` live (`n_K(θ_i(1)) > 0`, `i = 3..7`) — the l=2 five-live branch.

**Lemma 1 (the inactive prefix ends a block; `Y_2` dominates the suffix).**
Suppose `Y^ck_m > Y^ck_2` for some `m ≥ 3`. Let `{l..m'}` be the block
containing index 2 (`l ∈ {1,2}`), so `m'` is the first maximizer of `Y^ck`
among `i ≥ l`. Since `m ≥ 3 > l`, `max_{i≥l} Y^ck_i ≥ Y^ck_m > Y^ck_2`, so
`m' ≠ 2`; and `m' ≥ 3` unless `l = 1` and `m' = 1`, in which case index 2
starts the next block `{2..m''}` whose first maximizer `m''` among `i ≥ 2`
satisfies `m'' ≥ 3` (again because `Y^ck_m > Y^ck_2`). Either way the block
containing 2 extends past 2, so index 3 shares its common threshold
(`θ_3 = θ_2`), `n_K(θ_3) = n_K(θ_2) = 0`, and `c_3` is inactive — contradicting
"exactly `{c_1,c_2}` inactive" (thresholds are nested, `θ_1 ≤ … ≤ θ_7`, so
inactivity is a prefix). Hence `Y^ck_2 ≥ Y^ck_i` for all `i ≥ 3`, and the same
argument shows the block containing 2 ends exactly at 2. The block starting at
3 therefore has `l−1 = 2`, and the engine's `r_3` (largest `r < 3` with
`(1−c_r)F_r ≥ B_3`) equals 2, because
`(1−c_2)F_2 = q_ck Y^ck_2 ≥ q_ck·max_{i≥3} Y^ck_i = B_3`. ∎

**Block grouping.** Blocks are formed from `l = 1` by taking `m` = first
(smallest) maximizer of `Y^ck` among `i ≥ l`, block `{l..m}`, then `l = m+1`.
The **selected node of a block is its last index `m`**, and within a block
`Y^ck_i < Y^ck_m` strictly for `l ≤ i < m` (first-maximizer property). Block
maxima are weakly decreasing (the eligible set shrinks). By Lemma 1 a block
ends at 2. The first two ranks have two possible groupings:
- **(a) record-at-2**: `Y^ck_2 > Y^ck_1` and `Y^ck_2 ≥ Y^ck_i (i≥3)`; first block
  `{1,2}`. This is exactly the attaining-seller l=2 family (§6).
- **(b) `Y^ck_1 ≥ Y^ck_2 ≥ Y^ck_i (i≥3)`**: first blocks `{1},{2}`. Possible only
  out-of-regime (§6, §8-O2).

The map outputs are identical in both shapes.

**Step 1 — prefix constants.** `q_IN = F_2`, `w = (f_1c_1+f_2c_2)/F_2`.
Since all prefix costs are `< c_2` with `f_0 > 0` at `c_0 = 0`:
`0 < w < c_2` strictly.

**Step 2 — first active cutoff.** `m*` = first maximizer of `Y^ck` among `i ≥ 3`
(= selected node of the block containing 3). By Lemma 1, `r_3 = 2`, so
`s = θ_3(1) = 1 − B_3/F_2 = 1 − P^ck_2·Y^ck_{m*}`, and the engine range assertion
gives `c_2 ≤ s < c_3`. In the top-tie case `Y^ck_{m*} = Y^ck_2` this gives
`s = c_2` exactly. Also `s > 0` and `s < 1` (since `Y^IN_1 = P^ck_2 Y^ck_{m*} > 0`).

**Step 3 — active-suffix coordinates.** For `i = 1..5` (original index
`o = 2+i`): `a_i = f_o/F_o = a^ck_o` (exact identity in canonical_k coordinates);
`Y^IN_i = (selected-node profit)/q_IN = q_ck Y^ck_{sel(o)}/F_2 = P^ck_2·Y^ck_{sel(o)}`.
Then `Y^IN_1 = P^ck_2 Y^ck_{m*} = 1 − s`, and `Y^IN_1 ≥ … ≥ Y^IN_5 > 0`
(block maxima weakly decrease), so the ratios
`ρ_i = Y^IN_{i+1}/Y^IN_i ∈ (0,1]` — within a multi-index block `ρ_i = 1`, and
`ρ_i = 1` also across a block boundary tied at the top. `P^IN_i = Π_{l≤i}(1−a_l)
= P^ck_{2+i}/P^ck_2`, so `P^IN_5 = P^ck_7/P^ck_2 = q_ck/P^ck_2 = F_2 = q_IN`
(verified exactly in code).

**Step 4 — `h`.** `h = w/s`. By Step 1, `0 < w < c_2 ≤ s`, so `h ∈ (0,1)`
strictly. (Six-cost §1 additionally uses the activation inequality
`E(s) = q_IN(s−w) > M/K`; see §8-O3.)

**Step 5 — aligned quantities.** `U_i = 1 − P^IN_{i−1}Y^IN_i
= 1 − P^ck_{o−1}Y^ck_{sel(o)}`; `W_i = a_iY^IN_i`; `S_i`, `S`;
`D_i = 1 − Y^IN_i + S_i − w`; `G_i = S_i − Y^IN_i + P^IN_{i−1}Y^IN_i`;
`M' = 1 − q_IN(1+S−w)`; aligned prices `C_i = 1 − P^IN_i Y^IN_i
= 1 − P^ck_o Y^ck_{sel(o)}`.

**Lemma 2 (`U_i ≥ θ_{2+i}`, equality exactly at block starts).**
`θ_o = 1 − B_o/F_{r_o}` with `B_o = q_ck Y^ck_{sel(o)}` (the block max dominates
all later indices) and `r_o` = largest `r < o` with `q_ck Y^ck_r ≥ B_o`
(`Y^ck_0 := 1`). At a block start `o = l`, the previous block's last index
`o−1` has `Y^ck_{o−1} ≥ Y^ck_{sel(o)}` (block maxima decrease), so `r_o = o−1`
and `θ_o = 1 − P^ck_{o−1}Y^ck_{sel(o)} = U_i`. Inside a block (`l < o ≤ m`),
`Y^ck_{o−1} < Y^ck_{sel(o)}` strictly (first-maximizer property), so
`r_o ≤ o−2` and `θ_o = 1 − P^ck_{r_o}Y^ck_{sel(o)} < U_i` strictly
(`P^ck` strictly decreasing). ∎

**Lemma 3 (aligned seller).** The aligned seller keeps every mass
(`q_IN a_i/P^IN_i = f_{2+i}` exactly) and lowers each active cost:
`C_i = 1 − P^ck_o Y^ck_{sel(o)} ≤ 1 − P^ck_o Y^ck_o = c_o`, with equality iff
`o = sel(o)` (o is its block's last index). The `C_i` are strictly increasing
(`C_{i+1} − C_i = P^ck_{o}(Y^ck_{sel(o)} − (1−a^ck_{o+1})Y^ck_{sel(o+1)}) > 0`
since `Y^ck_{sel(o)} ≥ Y^ck_{sel(o+1)} > 0` and `1−a < 1`), `C_1 > s`
(`C_1 − s = P^ck_2 Y^ck_{sel(3)} a^ck_3 > 0`), and `0 < C_1`, `C_5 < 1`.
Hence the aligned seller is a valid distribution with mean
`M' = f_1c_1 + f_2c_2 + Σ f_{2+i}C_i = 1 − q_IN(1+S−w) ≤ M`, and
`M' ≥ f_1c_1 > 0`. Also `D_i ≥ D_1 = s − w > 0` (since `Y^IN_1 ≥ Y^IN_i`,
`S_i ≥ 0`), and `f_o(1−c_o) = q_ck a^ck_o Y^ck_o ≤ q_ck a^ck_o Y^ck_{sel(o)}
= q_IN W_i`, equality iff `o = sel(o)`. ∎

**Lemma 4 (polynomial identity).** At the mapped point, the `build_k8(5)`
polynomial equals condition (4) of six-cost §3 multiplied by the positive factor
`v t² M' Π_i D_i` (`v = (j+1)^{j+1} = 27`, `t = 100000`):
`poly = (4) · 27 · t² · M' · Π D_i`. This is six-cost §4's clearing
multiplication; `map_r5.py` verifies it exactly at every mapped point, with the
recurrence intermediates (`Y, E, U, G, W, M, q, A, w`) pinned to the physical
quantities of §1, and cross-checks the recurrence evaluator against the fully
expanded sparse polynomial (§7). Since `M' > 0` and `D_i > 0` at physical
points, `sign(poly) = sign((4))` there. ∎

**Conclusion of the map.** Every l=2 five-live physical configuration maps to
`(a_1..a_5, s, ρ_1..ρ_4, h) ∈ (0,1)^5 × (0,1) × (0,1]^4 × (0,1) ⊂ [0,1]^11`.
The recorded cube certificate (HALVES "Completed combination") gives
`poly ≥ 0` on the closed cube, hence `(4) ≥ 0` at every mapped point, hence —
by six-cost §3's envelope chain — the high test `S ≤ 1` at every actual
`K ≤ K_+` (prerequisites in §8).

## 3. Strictness audit

| Quantity | Status | Where used |
|---|---|---|
| `Y^ck_2 > Y^ck_1` (record-at-2) | **strict** — equality gives first maximizer 1, i.e. `l = 1` | attaining reduction (§6) |
| `Y^ck_2 ≥ Y^ck_i (i≥3)` | non-strict (ties allowed) | Lemma 1 |
| `0 < w < c_2 ≤ s < c_3` | `w < c_2` strict; `c_2 ≤ s` non-strict (equality at top tie) | `h ∈ (0,1)`, `D_i > 0` |
| `h ∈ (0,1)`, `s ∈ (0,1)`, `a_i ∈ (0,1)` | strict | cube membership |
| `ρ_i ∈ (0,1]` | non-strict upper (`ρ_i = 1` at within-block and cross-block ties) | cube membership |
| `M' > 0`, `D_i ≥ s−w > 0` | strict | sign flip poly ↔ (4) |
| `C_i` strictly increasing, `C_1 > s` | strict | aligned seller validity |
| `U_i ≥ θ_{2+i}` | non-strict; **strict inside multi-index blocks** | envelope evaluation |
| `f_o(1−c_o) ≤ q_IN W_i` | non-strict; strict inside blocks | sufficient condition (4) |
| `M' ≤ M` | non-strict (equality when all active blocks are singletons, e.g. B1's config) | K,M replacement |
| certificate `poly ≥ 0` | **non-strict** — excludes `S > 1`, does not classify `S = 1` | C1 §5.5, six-cost §4 |

The chain `(4) ≥ 0 ⟹ S ≤ 1` is non-strict throughout; a strict violation
`S > 1` would force `(4) < 0` and `poly < 0` at the mapped interior point,
contradicting the certificate. Equality cases (`S = 1`) are not classified.

## 4. Ties audit

- **Top tie `Y^ck_2 = Y^ck_{m*}`** (e.g. `Y_2 = Y_3`): `r_3 = 2` still holds
  (`≥` in the engine's tie rule), `s = θ_3 = c_2` exactly, and `θ_j = c_2` for
  every `j` tied at the top (B1 §5.4's observation). Verified exactly in
  `map_r5.py` (case `B1-pert tie Y2=Y3`, in-regime, full chain PASS).
- **Within-block structure**. Every earlier member has profit strictly
  below the selected last member by first maximization. Earlier members
  can occur in any order. The selected member remains the first suffix
  maximizer throughout the block.
- **Cross-block ties**. If selected m ties its immediate successor,
  m+1 starts and ends the next block. The preceding block can have
  multiple members. The equal aligned profits give ratio one.
- **Adverse least-price rule**: thresholds are computed by
  `canonical_k.exact_theta_at` (self-tested against brute-force adverse bidding
  including endpoints); the block common-threshold formula
  `max{0, 1 − F(c_m)(1−c_m)/F(c_{l−1})}` matches the engine at every index of
  every block — checked exactly on all test configurations.
- **Endpoint convention at `R = 0`** (precise note, §8-O1): when the first
  block's max satisfies `Y^ck_{m_1} > 1`, the engine returns `θ_i = 0` with the
  missed interval *empty* (cost never missed, since the reserve bid at `R = 0`
  is beaten), while the six-cost `max{0,·}` formula also returns 0. The two
  readings differ only at the single reserve `R = 0`; immaterial here because
  `n_K(0) = 0` and the high test evaluates `n_K` only at thresholds.

## 5. Bypasses audit

- **First-rank bypass** (`Y^ck_2 > Y^ck_1`): this *is* the l=2 condition under
  the attaining reduction (§6); it creates the block `{1,2}` with common cutoff
  `θ_1 = θ_2 = (1−Y^ck_2)^+`. In-regime inactivity of `c_1, c_2` is
  `(1−Y^ck_2)^+ ≤ d/K` (B1 §2.1–2.3).
- **Suffix bypasses** (`Y^ck_{o+1} > Y^ck_o`, `o ≥ 3`): create multi-index
  blocks `{l..m}`. The map groups them: `Y^IN` is constant within a block
  (`ρ = 1`), `U_i = θ_o` at the block start and `U_i > θ_o` strictly inside
  (Lemma 2), and `f_o(1−c_o) < q_IN W_i` strictly inside (Lemma 3). The
  six-cost envelope is evaluated at `U_i ≥ θ_o` — sound because the envelope is
  nondecreasing, lossy inside blocks. Verified exactly on in-regime bypass
  cases derived from B1's candidate (blocks `{3,4}` and `{3,4,5}`, full chain
  PASS) and on out-of-regime synthetic bypass cases.
- **No intermediate-bid improvement inside bypassed steps** (six-cost §1's
  threshold-formula argument) is inherited; the engine agreement check covers
  the resulting thresholds exactly.

## 6. Attaining-seller connection

Per the [README.md](README.md) branch correction: under LIVE_BLOCK's
attaining-seller hypotheses with an inactive first rank, `l = h` where `h` is
the least positive index maximizing `(1−c_i)F_i = q_ck Y^ck_i` — i.e. the first
maximizer of `Y^ck`. Hence for **attaining** sellers:
`l = 2 ⟺ h = 2 ⟺ Y^ck_2 > Y^ck_1` (strict; a tie gives `h = 1`) **and**
`Y^ck_2 ≥ Y^ck_i (i ≥ 3)` — exactly shape (a), record-at-2, first block `{1,2}`.
Shape (b) (`Y^ck_1 ≥ Y^ck_2`) has `h = 1` and is excluded for attaining sellers;
it can occur only out-of-regime as a non-attaining l=2 pattern (B1 §2.2 proves
in-regime record-at-1 forces `l = 1`; B1 §5.2 lists the out-of-regime case as
open). `map_r5.py` confirms shape (b) l=2 five-live configurations **exist**
out-of-regime at `K ≤ K_+` (case T6, `K ≈ 4.4762`, `c_1 = 0.0975 < d/K = 0.2556`),
and that the map and the full envelope chain verify there too — but such
configurations cannot have `S > 1` for `K ≤ K_+ < K_D^(7)` by B1 §2.1's
mass-collapse argument, so the certificate is never *needed* for them.

## 7. Verification (map_r5.py)

`python3 -B map_r5.py` (exact `Fraction` arithmetic throughout, assertions on).
All runs below were executed and passed (exit code 0):

1. **Expanded cross-checks**: the recurrence evaluator (mirroring
   `build_k8` step-for-step) is checked against the fully expanded sparse
   polynomial at `r = 2, 3, 4` on random dyadic points (802 / 14,267 / 238,372
   monomials) — PASS. With `--full-poly` also at `r = 5` (3,914,258 monomials,
   build 89.6 s — count matches STREAM.md exactly) on three dyadic points —
   PASS (3.6 s / 2.6 s / 3.8 s per point). With `--b1-poly` also at the **B1
   cube point itself** — PASS (26.0 s exact integer evaluation with the
   candidate's large denominators). Full flagged run: 222.9 s total, exit 0.
2. **Per-configuration suite** (81 K-independent checks + 15 K-dependent):
   nested thresholds; engine `m_i` = selected node; block common thresholds =
   engine `θ_i` = six-cost formula; `s = θ_3(1)`, `c_2 ≤ s < c_3`, `r_3 = 2`;
   `U_i ≥ θ_{2+i}` with equality iff block start; cube membership with
   strictness; `Y^IN` reconstruction from `(s, ρ)`; `P^IN_5 = F_2`;
   `a_i = f_{2+i}/F_{2+i}`; `M'` = aligned mean `≤ M`, `> 0`; aligned masses
   preserved; `D_i ≥ s−w > 0`; `C_i` strictly increasing, `C_1 > s`,
   `C_i ≤ c_{2+i}`; `f_o(1−c_o) ≤ q_IN W_i` with equality iff block last;
   `E(s) = q_IN(s−w)`; polynomial identity `poly = (4)·27t²M'ΠD_i` with
   recurrence intermediates pinned to physical quantities; `poly ≥ 0`,
   `(4) ≥ 0`; at actual `K`: l=2 five-live classification via exact `n_K`
   intervals, `E(s) > M/K`, envelope `n_K(θ_{2+i}) ≤ K_+ + (L(U_i)+(K_++1)G_i
   − M'/q_IN)/D_i`, and `S ≤ Bound = 1−(4) ≤ 1`.
3. **Configurations**: six synthetic structures (top tie, suffix bypass block,
   cross-block tie, ordered suffix, bypass chain, ordered-from-1 shape (b)) and
   three in-regime perturbations of B1's exact candidate (bypass `{3,4}`,
   bypass chain `{3,4,5}`, top tie `Y_2 = Y_3`) — all PASS (81 checks
   K-independently each; 96 with classification where an l=2 five-live `K ≤ K_+`
   exists in scan: T2 `K≈4.2067`, T3 `K≈4.3414`, T5 `K≈4.1393`, T6 `K≈4.4762`
   out-of-regime; the three B1 perturbations in-regime at `K = 4`). T1 and T4
   admit no in-scope classification (their `d` is too large), map identities
   still verified.
4. **B1 exact example** (`--b1-only` for just this): below.

### B1 exact example (candidate `polished_S=0.945285966516@K8_LO`, `K = 45436146362329341/10^16`)

Mapped cube point (all exact rationals; floats for readability):

| coordinate | value | float |
|---|---|---|
| `a_1..a_5` | `= a^ck_3..a^ck_7` | 0.0660230171, 0.0849330908, 0.0979813650, 0.1070660945, 0.1148698460 |
| `s` | `4649626664186875357386716941/50372360788588593566731751725` | 0.0923051172 (= `θ_3(1)`, matches B1's `θ(1)[3]`) |
| `ρ_1..ρ_4` | exact ratios of `Y^IN` | 0.9996626393, 0.9999804397, 0.9999750495, 0.9993982978 |
| `h` | `w/s` | 0.0272216980 |

Blocks `[(1,2),(3,3),(4,4),(5,5),(6,6),(7,7)]` (record-at-2, ordered suffix);
`c_2 ≈ 0.0799399450 < s`; `w ≈ 0.0025127020`; `M' = M ≈ 0.1319311069`
(equality: all active blocks singletons, so aligned prices = original costs);
`θ_1 = θ_2 = 211666721/4308787001 ≈ 0.0491244 < d/K ≈ 0.0492518` (inactive),
`θ_i > d/K` for `i ≥ 3` (live) — the in-regime l=2 pattern.

Chain results, all exact:
- recomputed `S` interval **equals** the stored zero-width interval
  `S = 0.9452859665157483`;
- condition `(4) ≈ 2.554334·10⁻² > 0`;
- polynomial value `≈ 3.640009·10⁵ > 0` (large because of the `27·t²·M'·ΠD_i`
  factor);
- envelope chain: `S = 0.9452859665 ≤ Bound = 1−(4) ≈ 0.9744566608 ≤ 1`.

So B1's best config lands **inside** the certified cube (interior point) with
polynomial value consistent with `S < 1` — C1 §7.4's requested check passes,
and the map is now documented and implemented.

## 8. Precise objections and scope limits

- **O1 (endpoint convention at `R = 0`, immaterial).** When the first block's
  max has `Y^ck_{m_1} > 1`, the engine's missed interval for those indices is
  empty (threshold 0 with `r_i = −1`), while the six-cost `max{0,·}` formula
  reads threshold 0 inclusively. They differ only at the single reserve
  `R = 0`; `n_K(0) = 0` and the high test never evaluates `n_K` away from
  thresholds, so no conclusion changes. Documented for precision.
- **O2 (shape (b) exists out-of-regime).** Non-record-at-2 l=2 five-live
  configurations exist at `K ≤ K_+` out-of-regime (T6: `K ≈ 4.4762`,
  `c_1 < d/K`). The map is uniform over shapes (a)/(b) and verifies there, but
  (i) attaining sellers never have shape (b) at `l = 2` (`l = h = 1`), and
  (ii) the argument below uses only the actual inactive-prefix length
  and requires no shape classification.
- **O3 (activation)**. If E(s)≤M/K then E(v)≤M/K for all v≤s.
  On the first cost interval the raw score K−M/E(v) is nonpositive.
  Induct over successive cost intervals. Every term with c_i<v
  uses a threshold ≤c_i where the running maximum is already zero.
  The raw score thus stays nonpositive, including at cost endpoints
  where the new weight vanishes. Since n(0)=0 this forces n(s)=0,
  contradicting the first live rank. Hence q_IN(s−w)>M/K regardless
  of the first cost's position relative to the activation threshold.
- **O4 (K-dependence split).** The map itself is K-independent (thresholds,
  blocks, `s`, `w`, `h`, ratios do not involve `K`); only the l=2
  *classification* is K-dependent (in-regime: `θ_i ≤ d/K`). The certificate at
  `K_+ = 454362/100000` covers actual `K ≤ K_+` via six-cost §§2–3's fixed-cap
  domination (C1 §7.1) — proved there. Envelope checks in
  `map_r5.py` are therefore only meaningful for `K ≤ K_+` (the script skips
  them above `K_+`; an early scan hit at `K = 6.875 > K_+` correctly failed the
  envelope bound, confirming the coverage boundary is real).
- **O5 (inherited prerequisites).** The chain from `(4) ≥ 0` to `S ≤ 1` uses:
  the prefix bound `n_K ≤ K+1` on `[0, c_7]` via conditioning on the seven-cost
  guarantee `γ_7 > K_+/(1+K_+)` (C1 §1); the §2 majorant and AM–GM bound (2)–(3)
  with `η_2 = 8/27`; the §3 envelope argument. None of these is re-derived
  here; the script verifies their *pointwise conclusions* exactly at each
  tested configuration (envelope inequalities, `S ≤ Bound ≤ 1`).
- **O6 (non-strictness).** The certificate and the map exclude strict
  violations `S > 1` only; `S = 1` equality classification is not provided
  (C1 §5.5, six-cost §4, HALVES §5.5).
- **O7 (lossy steps inside blocks).** Inside multi-index blocks the envelope is
  evaluated at `U_i > θ_o` strictly and `f_o(1−c_o) < q_IN W_i` strictly —
  sound (nondecreasing envelope; block-max domination) but lossy; equality
  holds exactly at block starts / block-last indices. No bypass configuration
  escapes the map because of this.
- **O8 (verification boundary).** `coverage_r5.py` checks index logs, not
  arithmetic; this note likewise does not re-run the Bernstein certificates.
  The map verification is exact pointwise evaluation plus structural identity
  checks, not a replay of the cube proof.

### 8.1 Reproduction

```sh
cd unified-k/eight-lab
python3 -B map_r5.py                 # full suite + B1 example (~6 s)
python3 -B map_r5.py --full-poly     # + r=5 expanded cross-check, dyadic points (~3-5 min, ~2 GB)
python3 -B map_r5.py --b1-poly       # + r=5 expanded cross-check at the B1 cube point (slow)
python3 -B map_r5.py --b1-only       # B1 example only
```

Files: [MAP_R5.md](MAP_R5.md) (this note), [map_r5.py](map_r5.py) (map,
verification suite, cross-checks). No git operations, no delegation, no
certificate replays. Runtime well under the 2-agent-hour budget.

## 9. Strictness below the cap (resolution of O6 for the target)

Let Δ=K_+−K>0. In six-cost/INACTIVE §3 keep the additive K in the
original raw expression, while using exactly the same fixed upper
coefficients and M' as before. This subtracts the constant Δ from the
comparison function at every positive argument, preserving monotonicity.
At a live threshold the running supremum is positive, so its zero
alternative may be discarded before taking this comparison. Therefore
n(θ_{2+i})+Δ ≤ bound_i for each live index. First bound the original score above by the sum of q W_i n(θ_{2+i}),
using nonnegativity of n and the weight comparison. Then add the debit
with those same aligned weights and apply the coefficient bound to give

    S_high + Δ q Σ_i W_i ≤ Bound ≤ 1.

The debit is strictly positive. This excludes high equality for two
inactive ranks under the inherited conditioning and envelope hypotheses,
including at the milestone odds and at any attaining odds no larger
than the witness upper odds 4.5436146362329342 < 4.54362. It does
not decide equality at the cap. The default map_r5.py suite now tests
both strengthened inequalities on its applicable configurations.

## 10. Conditioning and polynomial coverage

Seven-cost SHARP gives γ₇>82224/100000>454362/554362≥K/(1+K).
Condition on C<c₇, of probability p. For v≤c₇ every positive-profit
bid is below c₇ and its profit scales by p on restoring the top atom.
The adverse tie order is unchanged and zero profit permits opt-out.
The top atom contributes no missed surplus. Thus losses scale by p
while first-best welfare is at least p times the conditional benchmark.
The conditional pointwise reserve law remains feasible on this prefix.
Canonical minimality gives N≤1, hence n≤K+1. Together with O3 and
C1 §7.1 this supplies the inputs to §9 even without a first-cost
activation assumption. The argument requires exactly two inactive
positive ranks and K below the cap for strictness.

Expand first in the final three ratio coordinates. For 119 of the
120 suffix indices all seven first-ratio controls are nonnegative
on the base cube (595+238). For suffix (5,4,3) the degree-six
first-ratio polynomial has seven nonnegative controls on each closed
half. At the seam both representations give the same value
Σ binom(6,i) b_i / 64 for original controls b_i, by evaluation at
1/2. Nonnegative Bernstein weights therefore give the inequality
throughout the closed cube, including ratio endpoints.

Run python3 -B coverage_r5.py for recorded indices only. Run
python3 -B replay_r5.py to recompute all three batches sequentially
in a fresh directory. The first batch deliberately stops after 599
successful controls (exit 2, PARTIAL). Four redundant controls for
the special suffix are discarded. The second batch covers 238 and
the final batch verifies the two halves. Only their union suffices. The fresh arithmetic replay reached
`PASS r=5 arithmetic replay` with 599 initial roots, 238
remaining roots and 14 local controls. After discarding the
four redundant roots the coverage check counted 595+238 full
root controls and verified both closed halves for the one
remaining suffix.

## 11. Every high test with at least two inactive positive ranks

Take any normalized seller with eight distinct costs of positive mass,
minimum cost zero, and high buyer value 1 above the top cost. Let
0<K≤K₊. The conditioning argument in §10 gives the prefix bound up
to c₇. Let j be the number of zero terms in the high test. Threshold
nesting and monotonicity of n put them at indices 1 through j. If j=7,
the score is zero. For 2≤j≤6 put r=7−j and s=θ_{j+1}(1).

The coordinate map in §2 works with j in place of 2 and r in place
of 5. Each block has a common cutoff. Since the scores at ranks j and
j+1 differ in activity, j ends a block. The previous selected price
c_j weakly dominates the next block's profit when both bids are
available. Thus c_j≤s<c_{j+1} by the block cutoff formula. Put
q=F(c_j) and let w be the mean of the first j+1 atoms conditional
on C≤c_j. Then 0<w<c_j≤s and 0<h=w/s<1. The aligned profits are
the selected block profits divided by q, so Y₁=1−s and all r−1
ratio coordinates belong to (0,1]. Suffix hazards are unchanged and
are in (0,1). This gives the full (2r+1)-coordinate point. As in §2,
each aligned price C_i is at most the original price and exceeds s.
The aligned mean M' is positive since the low atoms are unchanged.
The aligned gains at the comparison points satisfy D_i≥s−w>0.

Because n(s)>0, the induction in §8-O3 gives E(s)>M/K.
The argument of C1 §7.1 uses j AM–GM factors, with repetitions
as needed, for all positive low costs c₁ through c_j. It gives the
fixed coefficients in six-cost §2 with η_j=(j/(j+1))^(j+1).
The derivation of the estimate L(U_i) in that section uses only
the coefficient cap, U_i≥s and the low mean w. Thus it applies for
each of these j. Apply the running maximum comparison in six-cost
§3 and the debit of §9. With Δ=K₊−K this gives

    S_high + Δ q Σ_i W_i ≤ Bound.

For j=2, the cube check is the combined five-live proof in §10.
For j=3,4,5,6, use the all-ratios cube checks in C1 §3.3 with r=4,3,2,1.
The denominator clearing factor is (j+1)^(j+1) t² M' Π_i D_i
with t=100000. In the polynomial of six-cost §4, the only
dependence on j beyond r is the pair of integers
j^(j+1), (j+1)^(j+1). These are the two integers generated by
build_k8 at total_positive=7. The certified polynomial at K₊
therefore gives Bound≤1 for each j. For K<K₊ and r>0, the
positive debit also rules out S_high=1.

This exclusion is pointwise in the normalized high value. The
proof uses neither stationarity nor the existence of a seller
that attains the worst ratio. The reduction for the universal
milestone follows seven-cost SHARP §3. Fewer than eight costs
are handled by the seven-cost guarantee. A positive minimum
cost can be subtracted as in SHARP, preserving raw loss under
the corresponding reserves and decreasing the benchmark. For
the resulting seller the seven-cost conditioning rules out a low
test failure. Divide by the value of any remaining failing high
test, so the normalized first-best welfare at that value is 1.
The cases still to check for a strict high-test failure have
j=0 or j=1.

Replay the smaller four cubes with assertions enabled:

    for r in 1 2 3 4; do
        python3 -B c1_verify_full_k8.py "$r" || exit
    done

The five-live arithmetic replay is specified in §10.
