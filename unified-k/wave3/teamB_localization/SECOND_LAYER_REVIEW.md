# Independent review of SECOND_LAYER.md and verify_second.py

Reviewer: independent sub-agent. Prior theorems (WINDOW, COUPLED_PRICE,
INACTIVE_MASS, INACTIVE_TRANSFER, LIVE_BLOCK, HARMONIC, GEOMETRIC_WEIGHT,
UPPER406, THREE_LIVE) are taken as hypotheses. No replays were run; both
were already running or done per the tasking.

## Verdict

No blocking analytic-inequality, interval-direction, or constant finding.
The score cancellation, rank-dependent harmonic rescaling, interval
directions, and application constants were independently re-derived and
match the document and code. Three nonblocking objections are recorded
below: two missing proof steps in SECOND_LAYER.md (the all-values-exceed-h
lemma needed for the T_j bound, and the full-nonroot radial identity needed
for the F₀+N extension), and one robustness gap in verify_second.py's
patch() helper.

## Independent derivations (checks with no objection)

### Frozen equation and score cancellation

The frozen equation at a first-level occurrence v is
`L_v n_v = K(L_v−y) + Σ g_j(v) n_child`. This matches LIVE_BLOCK's
`L_v n_v = K L_v − d + Σ g_vi n_child` with `d = Ky`. The identity `d = Ky`
was re-derived from COUPLED_PRICE: `d = C−1−z+μ = (S+K)y − 1 − Jy +
1−(p+1+L)y = (S+K−J−p−1−L)y`, and substituting `S = 1+p(1+k')`,
`J = pk'−L` gives `(1+p+pk'+K−pk'+L−p−1−L)y = Ky`. Confirmed.

Summing with first-level weights `z_i/L_v`:
- LHS: `Σ z_i n_v = C` (from INACTIVE_MASS, `Σ s_i = C` with `s_i = z_i n_v`).
- First RHS term: `K Σ z_i (1 − y/L_v) = K(z − yW₁)` where `W₁ = Σ z_i/L_v`.
- Second RHS term: `T` (definition).

Hence `C = Kz − KyW₁ + T`, giving `T = C − Kz + KyW₁`. Confirmed.

### Lower bound on T/D

`T = (S+K)y − KJy + KyW₁ = y(S + K(1−J+W₁))`, and `D = Sy`, so
`T/D = 1 + K(1−J+W₁)/S`.

- If `1−J+W₁ ≥ 0`: `T/D ≥ 1 ≥ d` (since `d ≤ 1` always). Valid.
- If `1−J+W₁ < 0`: `T/D = 1 − K(J−W₁−1)/S`. Using `K ≤ κ`,
  `J ≤ J_hi`, `W₁ ≥ W`, `S ≥ S_lo` (all directions correct for a lower
  bound when the subtracted term is positive):
  `K(J−W₁−1)/S ≤ κ(J_hi−W−1)/S_lo`. Note `J_hi−W−1 ≥ J−W₁−1 > 0`
  in this case, so the positive part is active. Hence
  `T/D ≥ 1 − κ(J_hi−W−1)/S_lo`, and `d = [1−κ(J_hi−W−1)₊/S_lo]₊`
  is a valid lower bound. Confirmed.

### Denominator bounds for Y_j

For live ranks, `Y_j = F_j(1−c_j)/F`. The claim
`E(1)−E(c_j) ≥ F_j(1−c_j)` was re-derived: with `E(v) = Σ_i f_i(v−c_i)₊`,

    E(1)−E(c_j) = Σ_i f_i[(1−c_i)₊ − (c_j−c_i)₊]
                = F_j(1−c_j) + Σ_{i>j} f_i(1−c_i)₊ ≥ F_j(1−c_j).

Confirmed. Since child values are `≤ c_j` (children sit below the parent's
cutoff for rank j), `L_child = E(v_child)/F ≤ E(c_j)/F ≤ D − Y_j`.

For inactive positive ranks, `Y_j = A = 1−b`. The claim
`E(c_j)/F ≤ b−μ = D−A−z` was verified: `c_j ≤ c_l = b` for inactive j, E is
increasing, and `E(b)/F = b−μ = (1+L)y` (COUPLED_PRICE). Also
`D−A−z = (S−p−J)y = (1+L)y` (using `S = 1+p+pk'`, `J = pk'−L`), so
`D−A−z = b−μ`. Since `z ≥ 0`, `E(c_j)/F ≤ D−A−z ≤ D−A = D−Y_j`. Confirmed.

`Y_j ≤ A` for live ranks is direct from LIVE_BLOCK ("every live high bid
profit divided by F is at most 1−c_l") and cited in HARMONIC.md. Confirmed.

### The (v−c_j)₊/(1−c_j) ≤ (v−h)/(1−h) bound

For `f(c) = (v−c)/(1−c)` on `c ∈ [h, v]`:
`f'(c) = (v−1)/(1−c)² ≤ 0` since `v ≤ 1`. So f is decreasing and
`f(c_j) ≤ f(h)` for `c_j ≥ h`. The `c_j > v` case gives `(v−c_j)₊ = 0`.
Confirmed.

### T_j ≤ Bρz_j with ρ = h(J−M)/(1−h)

`T_j ≤ B (f_j/F) Σ_first (z_i/L_v)(v−c_j)₊` (child scores `≤ K+1 ≤ B`).
Using the ratio bound and `z_j = f_j(1−c_j)/F`:

    T_j ≤ B z_j/(1−h) · Σ_first w_i(v_i−h).

The critical step is `Σ_first w_i(v_i−h) ≤ h(J−M)`. This requires two
facts:
1. **All nonroot values exceed h** (INACTIVE_TRANSFER.md:43, LIVE_BLOCK.md:78:
   "Every positive selected value exceeds h, by the minimum-value
   argument"). Therefore every term `w(v−h)` in the nonroot sum is
   positive, and `Σ_first w(v−h) ≤ Σ_nonroot w(v−h)` (first-level is a
   subset, all terms nonnegative).
2. **Flow cancellation** (INACTIVE_MASS): `Σ_nonroot w(v−h) ≤ z/Q − hH`.
   With `z/Q = hJ` (from `z = Jy`, `Q = y/h`) and `H ≥ M`:
   `Σ_nonroot w(v−h) ≤ hJ − hM = h(J−M)`.

Both facts are available in the dependencies, so the bound is valid.
However, SECOND_LAYER.md cites only "flow cancellation Σ_nonroot wv≤z/Q=hJ"
without mentioning fact 1 (all values exceed h), which is essential: without
it, `Σ_first w(v−h) ≤ Σ_nonroot w(v−h)` would be false (deeper nodes with
`v < h` would contribute negative terms to the nonroot sum). See
Objection 1.

### The e bound

`Σ T_j(1/Y_j − 1/A)`: inactive ranks have `Y_j = A` so their terms vanish.
For live ranks, `T_j ≤ Bρz_j` and `z_j/Y_j = a_j` (since `z_j = a_j y_j`
and `Y_j = y_j`), `z_j/A` stays as is. So

    Σ T_j(1/Y_j − 1/A) ≤ Bρ Σ_live (a_j − z_j/A) = Bρ(Σ_live a_j − z/A).

With `Σ a_j ≤ t` (upper bound on log C) and `z/A = Jy/(py) = J/p`:
`≤ Bρ(t − J/p) = e`. Confirmed.

### Rescaling and Cauchy/Jensen

Rescale `T_j' = T_j · dD/T` (scaling down since `T ≥ dD`). Then:

    Σ T_j'/Y_j = (dD/T) Σ T_j/Y_j
               = (dD/T)[Σ T_j(1/Y_j − 1/A) + T/A]
               ≤ (dD/T)·e + dD/A
               ≤ e + dS/p = b₀,

using `dD/T ≤ 1` and `D/A = Sy/(py) = S/p`. Confirmed.

For the Cauchy bound, let `w_j = T_j'/(dD)` (sums to 1) and `x_j = Y_j/D`.
The harmonic mean inequality `Σ w_j/x_j ≥ 1/(Σ w_j x_j)` with
`a_j = D/Y_j` gives `Σ w_j Y_j · Σ w_j/Y_j ≥ 1`, i.e.,
`Σ T_j'Y_j · Σ T_j'/Y_j ≥ d²D²`. With `Σ T_j'/Y_j ≤ b₀`:
`Σ T_j'Y_j ≥ d²D²/b₀`, so the weighted mean `Σ w_j x_j ≥ d/b₀`.

Jensen on the convex function `1/(1−x)`:

    Σ w_j/(1−x_j) ≥ 1/(1 − Σ w_j x_j) ≥ 1/(1−d/b₀) = b₀/(b₀−d).

The LHS is `Σ T_j'/(dD) · D/(D−Y_j) = (1/d) Σ T_j'/(D−Y_j)`. Hence
`Σ T_j'/(D−Y_j) ≥ d·b₀/(b₀−d) = d + d²/(b₀−d)`. Confirmed.

`b₀ > d` follows because each `Y_j/D ≤ A/D = p/S < 1` (since
`S = 1+p(1+k') > p`), so the weighted mean `< 1`, and `d/b₀ ≤ mean < 1`.
Confirmed.

Since `T_j ≥ T_j'` (rescaling down) and `N ≥ Σ T_j/(D−Y_j)` (each child's
denominator `≤ D−Y_j`), we have `N ≥ Σ T_j'/(D−Y_j) ≥ d + d²/(b₀−d)`.
Confirmed.

### Radial stationarity with F₀+N

From INACTIVE_TRANSFER (2): `Σ_nonroot w(K+1−n_v) = (1+H)/q`. Expanding:

    (K+1)H − Σ_nonroot w n_v = (1+H)/q = (1+H)C/Q
    ⇒ H(K+1−C/Q) = C/Q + Σ_nonroot w n_v.

The full nonroot score sum `Σ_nonroot w n_v` includes both first-level and
second-level scores, so `Σ_nonroot w n_v ≥ F₀ + N` (where `F₀` is the
HARMONIC first-level floor and `N` is the second-level score). With
`B ≥ K+1` and `R ≤ C/Q`:

    (B−R)H ≥ (K+1−C/Q)H = C/Q + Σ_nonroot w n_v ≥ R + F₀ + N.

Confirmed. Note that LIVE_BLOCK's displayed radial identity
`(K+1−C/Q)H ≥ C/Q+C/D` captures only first-level scores; the extension to
`F₀+N` requires the full-nonroot identity from INACTIVE_TRANSFER (2), which
SECOND_LAYER.md does not cite explicitly. See Objection 2.

### Application constants

All constants in the Application section were checked against
verify_second.py:

- `κ = 4.053`: `'4050'→'4053'` in the common patch. B becomes `5053*U/1000`
  via `'5050'→'5053'` in tangent_cut. Confirmed.
- `n = 258`: `'48*328'→'48*258'`, `'656*P'→'516*P'` (656=2·328, 516=2·258).
  The AM-GM divisor `516` in `finite()` matches `2n = 516`. Confirmed.
- `chord m = 241`: `'300,g0'→'241,g0'`. Confirmed.
- `δ ≤ .015`: `'120,10000'→'150,10000'`, `'12000000'→'15000000'`. Confirmed.
- Optional errors `.049, .055, .041, .032, .023`: base errors
  `.03/.03/.01/0/0` plus increments `{24:19, 29:25, 30:31, 32:32, 36:23}`
  (from `'24:12,29:18,30:22,32:23,36:14'→'24:19,29:25,30:31,32:32,36:23'`)
  give `.049/.055/.041/.032/.023`. Confirmed.
- Startup floor `.134` below 30, `.140` retained at 29: `'30:135'→'30:134'`,
  `'F(135,1000)'→'F(134,1000)'`, and the nested
  `.replace('30,215,135','30,215,134')`. Confirmed.
- Below-24 errors `.068` (below 20), `.0418` (20–24), `.0411` at
  `r_lo ≥ .0122`: `'51,1000'→'68,1000'`, `'314,10000'→'418,10000'`,
  `'308,10000'→'411,10000'`, `'90,10000'→'122,10000'` (and the
  corresponding `*0000000` variants). Confirmed.
- Shift allowances `.044` and `.040` dominating `11δ/4` and `10δ/4`:
  `'330,10000'→'440,10000'`, `'300,10000'→'400,10000'`. With `δ ≤ .015`:
  `11·.015/4 = .04125 < .044` and `10·.015/4 = .0375 < .040`. Confirmed.
- Rectangle assertions at 4.06 (outer bound for κ=4.053): `exp(1.63)>5.06`
  (degree-6 Taylor), `5.06/(4.06·1.63−1)>.8`, `1/4.06>.24`,
  `53/(1+1/4.06)<43`, `2·43·4.06<400`. All match WINDOW.md's rectangle.
  Confirmed.
- `A₀ = 4.037`: `'s+4*U,h0'→'s+4037000000,h0'`, `'dd(4*U,S)'→'dd(4037000000,S)'`.
  The lower C/Q bound uses `5037000000 = 1+A₀`. Confirmed.
- `g₀/(1−g₀) > 4.037` assertion unchanged from WINDOW. Confirmed.

### Code-to-math mapping in finite()

The inserted code in `finite()` was mapped to the SECOND_LAYER.md formulas:

- `bonus = max(0, U − du(mu(B−U, max(0, mu(P,K)−l−w−U)), s))` corresponds
  to `d = [1−κ(J_hi−W−1)₊/S_lo]₊`. Here `B−U = κ`, `mu(P,K)−l` is an upper
  bound on `J = pk'−L` (code `K` is the upper BRIDGE profit parameter
  `k'_hi`), `w = dd(md(t,j0),t−j0)` is the rounded-down HARMONIC floor `W`,
  and `s` is `S_lo`. The subtraction uses `du` (rounds up), making `bonus`
  a rounded-down lower bound on `d`. Confirmed correct direction.
- `rho = du(mu(E,h1),U−h1)` is an upper bound on `ρ = h(J−M)/(1−h)`
  (`E = mu(P,K)−l−mass` upper-bounds `J−M`, `h1` upper-bounds `h`).
  Conservative for the upper bound `e = Bρ(t−J/p)`. Confirmed.
- `slack = max(0, t − dd(max(0,md(p,k)−L),P))` upper-bounds `t−J/p`
  (`t` upper-bounds log C, `dd(...,P)` lower-bounds `J/p`). Confirmed.
- `den = mu(mu(B,rho),slack) + mu(bonus,du(S,p))` upper-bounds
  `b₀ = e + dS/p` using the rounded-down `bonus` for `d` consistently
  (the doc states "rounded-down d throughout the rescaling"). Confirmed.
- `if bonus and den<=bonus: return` rejects when `b₀ ≤ d`, matching
  "In particular b₀>d". Confirmed.
- `bonus += dd(md(bonus,bonus),den−bonus)` adds the `d²/(b₀−d)` Cauchy
  correction, implementing `N ≥ d + d²/(b₀−d)`. Confirmed.
- `mass = max(mass, dd(cq + md(B,dd(md(budget,j),budget−j)) + bonus, B−cq))`
  solves `(B−R)H ≥ R+F₀+N` for `H`: `cq` is `R`, the
  `md(B,dd(md(budget,j),budget−j))` term is `F₀`, `bonus` (updated) is `N`,
  denominator `B−cq` is `B−R`. Confirmed.
- `j += md(j,j)/516` and `j0 += md(j0,j0)/516` implement the AM-GM
  correction `v → v+v²/(2n)` with `n=258`. Confirmed.
- `budget = logone(c1−U) − md(z,z)/516 − ...` subtracts the hazard debit
  `z_lo²/(2n)` with `n=258`. Confirmed.

### Script mechanics

- `patch()` checks presence (`if a not in src: raise`) but not uniqueness.
  All current pairs were manually verified to have the intended replacement
  count. See Objection 3.
- Module attribute mutation order is correct: `tangent_cut.cpp/py` are
  modified (5050→5053, then `finite()`, then box reset) before
  `verify_tangent_price.py` is exec'd, which imports `tangent_cut` and
  picks up all modifications.
- The `--python` flag propagates through `sys.argv` to
  verify_tangent_price.py's `assert sys.argv[1:] in ([],['--python'])`.
- The box reset prepends `box_mass=low_mass; box_x=box_w=0;` and updates
  inside the `if(L<=U)` block, matching WINDOW.md's description. When
  `L_hi > 1` the block is skipped and defaults persist. Confirmed.
- C++ and Python paths in `finite()` produce equivalent logic (generator
  expression vs unrolled two-endpoint evaluation; `//` vs `/`; semicolon
  handling). Verified line by line.

## Objections (nonblocking)

1. **Missing lemma: all nonroot values exceed h**
   ([SECOND_LAYER.md:30-33](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/SECOND_LAYER.md:30)).
   The step "Consequently `T_j≤Bρz_j` for live ranks with
   `ρ=h(J−M)/(1−h)`" requires `Σ_first w(v−h) ≤ Σ_nonroot w(v−h)`, which
   holds only because every nonroot value exceeds `h` (INACTIVE_TRANSFER.md:43,
   LIVE_BLOCK.md:78, "minimum-value argument"), making all `w(v−h)` terms
   positive. Without this, deeper nodes with `v < h` would contribute
   negative terms to the nonroot sum and the first-level sum could exceed
   the total. The doc cites only "flow cancellation `Σ_nonroot wv≤z/Q=hJ`"
   without mentioning the positivity prerequisite. The bound is valid given
   the dependency, but one sentence citing the minimum-value argument
   should be added.

2. **Radial identity extension not cited**
   ([SECOND_LAYER.md:47-48](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/SECOND_LAYER.md:47)).
   "Radial stationarity gives `(B−R)H≥R+F₀+N`" uses the full-nonroot
   identity `Σ_nonroot w(K+1−n_v) = (1+H)/q` from INACTIVE_TRANSFER (2),
   which captures all levels' scores. LIVE_BLOCK's displayed radial
   identity `(K+1−C/Q)H ≥ C/Q+C/D` captures only first-level scores.
   The extension from `C/D` to `F₀+N` is valid (since
   `Σ_nonroot w n_v ≥ F₀+N`) but the doc should cite INACTIVE_TRANSFER (2)
   explicitly rather than just "radial stationarity."

3. **`patch()` lacks uniqueness assertions**
   ([verify_second.py:11-15](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_second.py:11)).
   `patch()` uses `str.replace` (replace-all) and only checks presence,
   not uniqueness. Unlike `edit()` in verify_tangent_price.py (which
   asserts `s.count(a)==1`), a pattern appearing multiple times would be
   silently replaced everywhere. All current pairs were manually verified
   to have the intended count, but the helper is fragile for future edits.
   Recommend adding count assertions as in `edit()`.

## Notes (no action required)

- The "prefix correction" warning ("Adding the prefix correction to N could
  double count second-level nodes") is appropriately cautious. The
  GEOMETRIC_WEIGHT product bound and the SECOND_LAYER N bound both touch
  second-level nodes; combining them requires care not to count the same
  occurrences twice. The doc correctly flags this without claiming a
  combined bound.
- The code's `bonus` variable serves double duty: first as the rounded-down
  `d` for the rescaling, then (after `bonus += dd(md(bonus,bonus),den−bonus)`)
  as the lower bound `d + d²/(b₀−d)` on `N`. This is consistent with the
  doc's "rounded-down d throughout the rescaling."
- Replay-dependent claims not independently confirmed (per tasking):
  PROJECTED minimum margin `473095845` trillionths; C++ box counts
  `5241 8339 212553 198975 47759 16317 13415 16571 20105`; PASS of the
  re-exec'd checkers at cap `4053/1000`.
- The filename `verify_cap4050.py` retains "4050" after being patched to
  cap 4053. Cosmetic only (same pattern as WINDOW's 4052).

## Reviewed snapshots

- `SECOND_LAYER.md`: `3ccd1de71ccec12dfe0a4a2b545e536badf405a4ecebd785d62e82527f4ad7b3`
- `verify_second.py`: `023b93849e1e718b3bb4af4b963960a3b653f7fe6285e53820d1ecc07a568775`
- `tangent_cut.py`: `3a4dbed16485a2c761a76c95cb3265877d2fa0827665a9e604efff47735e9ffe`
- `verify_cap4050.py`: `4bd1afc8f09db2f400d9e4e7743dd502965c74efe2a7d5976148713cb598242e`
- `verify_tangent_price.py`: `6a85b80f0f5e4a53d39941d6fc657ce48c8f78e187d24a58abf9f4e786f60806`
- `WINDOW.md`: `7dd41066d4b9aa68c3f0a108a58236c34a7c28f41208c8efaf96f3ed5d2553a6`
- `COUPLED_PRICE.md`: `a1889dc043d768e4cc0ee80966e5c2418bd41093f5d813f3fe53c2823f1945c7`
- `INACTIVE_MASS.md`: `dc66454e4be357c9a3d11a7c2ca9fc901d7368bac76ded2bd288f55d701dab4d`
- `LIVE_BLOCK.md`: `0a4d9a15daf0f60d2918f8a61df4ac484a32de878933c4f107222cde4ded363b`
- `HARMONIC.md`: `e19893c50e1ca5ab77e30af268f55471d2537082fb47aa49c126677bf562226b`
- `GEOMETRIC_WEIGHT.md`: `f261260d15b0384347414df90624594212bda4a83ec2ab8b090b0a03526a3b01`
- `UPPER406.md`: `7be93b75509ebbf712723947cfa92cf70502d67385222a6f1090e5eb0242a366`
