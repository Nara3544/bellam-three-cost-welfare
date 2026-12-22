# Independent review of the coupled price cut (401–600 costs)

## Verdict

No blocking analytic-inequality, interval-direction, or constant finding in the
reviewed snapshots. Every rounding direction in `coupled_cut.py` and both edit
paths of `verify_coupled_price.py` was re-derived and is outward-correct; all
scalar constants in `verify_coupled_price.py` were recomputed by hand and hold.
There are three nonblocking objections (two missing proof steps in
`COUPLED_PRICE.md`, one robustness gap in the edit scripts) and one
tie-sensitivity note. This was an analytic review: per the tasking I did not
run or duplicate the in-progress Python replay, so the witness excess, the two
global margins, the box counts, and the PASS of the re-exec'd length/mass
checkers at cap 4047/1000 are not independently confirmed here.

## Independent derivations (checks with no objection)

### Coordinate conversion ([COUPLED_PRICE.md:11-22](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/COUPLED_PRICE.md:11))

All derived identities re-derived independently and confirmed:

- `h=(1+r)/(1+r+p)` follows from `q=(1−h)/h` and BRIDGE's `q=p/(1+r)`; it is
  also consistent with S54's `Qh=C/(S+K)`, which gives `qh=1/(S+K)`.
- `C=(S+K)y` is exactly STEP_LENGTH's `Z=Sy−1=C−1−Ky`.
- `z=Jy` with `J=pk'−L` follows from `z=Z+μ`, `Z=Sy−1`, `μ=1−(p+1+L)y` and
  `S=1+p(1+k')`: `z=(S−p−1−L)y=(pk'−L)y`.
- `μ=1−(p+1+L)y` follows from `b=1−py` and `b−μ=(1+L)y`; the latter matches
  STEP_LENGTH's `E(b)/F=b−μ=(1+L)y` (and `E(b)/F=b−μ` is exact for a discrete
  seller).
- `(p+L)y≤1−h` from `μ≥(1−Q)h` (LIVE_BLOCK), `μ=1−(p+1+L)y`, `Qh=y`.
- `y≥[1−(1+D)h]₊/p` from `b≤(1+D)h` and `b=1−py`; `y≤1/(p+1+L)` from `μ≥0`.

### Tangent proof from INACTIVE_BYPASS (2)

Each step re-derived:

- Multiplying INACTIVE_BYPASS (2) by `(1−c)/(Kc)`: the left side becomes
  `RC₁(1+H)(1−c)/(Q₁²Kc)=(C/Q)(1+H)/K`, using `R=c/x`, `x=(1−c)/Q₁` and
  `C₁/Q₁=1/q=C/Q`. Confirmed.
- Per retained term, `ℓ(1−c)/c=(v−c)/c=(t−x)/(1+x)` with `v=h(1+t)`,
  `c=h(1+x)`. The bracket satisfies
  `1−δ/(KZ)−δg/(KZ²) ≤ 1−δ/(KZ) = u/(1+u)` **exactly**, using
  `δ/(KR)=h/c`, `R=c/x`, and the shared cutoff `xZ=h(1+u)`; the dropped `g`
  term is nonpositive. Confirmed.
- `(t−x)/(1+x) ≤ T/(1+u)` for `T=(t−x₀)₊`: at retained parents `t>x≥x₀`, and
  `(t−x)(1+u)−(t−x₀)(1+x) < (x₀−x)(1+x) ≤ 0` whenever `u≤x` (proved by
  bounding `t(u−x) < x(u−x)`). Confirmed, including the `x₀=0` case.
- Cutoff bound consequences: `h(1+u)≤b−α(v−b)` with `b≤(1+L)h` gives
  `u≤L−α(t−L)`; with `α≥L/p`, `T≤t`, `D≥L`, `P≥p` this weakens to
  `u≤L[1−(T−D)/P]` for `T≥D`, and replacing `L≤D` is valid because `u>0`
  forces the factor `1−(T−D)/P>0`. For `T<D`, `u≤x≤L≤D`. Confirmed.
- `φ(u)=u/(1+u)²` has `φ'=(1−u)/(1+u)³≥0` and `φ''=(2u−4)/(1+u)⁴<0` on
  `[0,1]`; the tangent at `D` with `u≤D−(D/P)(T−D)` gives exactly
  `φ(u)≤D/(1+D)²·[1−a(T−D)]`, `a=(1−D)/((1+D)P)`. Reducing `a` (including
  `a=0`) preserves validity in both regimes `T≥D` and `T<D`. Confirmed.
- `T²≥4T−4` gives `T[1−a(T−D)]≤[1−a(4−D)]T+4a`; the latter is nonnegative at
  omitted nodes because `1−a(4−D)≥4a` for `P≥9, D≤1` (equivalent to
  `a≤1/(8−D)`, which follows from `a≤(1−D)/(9(1+D))` and
  `(1−D)(8−D)≤9(1+D) ⟺ D²−18D−1≤0`, true at `D≤1`). Confirmed; this is also
  exactly why the code applies the `a`-correction only when `P≥9`.
- Flow cancellation `Σwt≤J−H` re-derived from LIVE_BLOCK's `Σwv≤z/Q` with
  `z=Jy`; `ΣwT≤J−H−x₀W₀` re-derived by splitting first-level nodes
  (`v≥c` by THREE_LIVE, so `t≥x≥x₀` and `T=t−x₀` exactly) from other nodes
  (`v>h` so `t>0` and `T≤t`). Confirmed.
- Final assembly re-derived: with `h(H)=[1−a(4−D)](J−x₀W₀)−H[1−a(8−D)]`
  decreasing in `H` exactly when `1−a(4−D)≥4a`, one gets
  `LHS(M)≤LHS(H)≤KD·h(H)≤KD·h(M)`, and `h(M)` upper-bounded by
  `ĝ=E−a[(4−D)E−4M]` (identity verified by expansion with
  `E=J_hi−M−x₀W`). The doc's `max(0,(4−D)E−4M)` is exactly the minimum of the
  independent `a=0` test (bracket `E`) and the `a>0` test (bracket `ĝ`);
  both are necessary, so the combined form is valid. Confirmed.

### Radial and harmonic bounds (M and W)

- `M=(R+BAj/(A−j))/(B−R)` re-derived from INACTIVE_MASS (2)
  `H≥(C/Q+S*)/(L−C/Q)` with the HARMONIC score bound `S*≥L·aJ/(a−J)`. Key
  point verified: HARMONIC's `L` is itself an *upper bound on K+1*, so
  `B=5.048≥K+1` is used consistently in `Z=C/B`, in the debit
  `(z−C/B)/(1−b)`, and in the denominator `B−R`; the doc's
  "debit ≤ (z−C/B)/(1−b)" was verified via `z=Jy`, `C=(S+K)y`, `K≤4.048`,
  `b≥h`, and `z≥C/B` (from LIVE_BLOCK's `C≤(K+1)z`).
- `j≤J_B` verified: `J_B=−log(1−(1+K/S)/B)` from
  `C/(1+z−μ)=(S+K)/S` (re-derived from `C=(S+K)y`, `1+z−μ=Sy`), and
  `(1+4/S_hi)/B≤(1+K/S)/B` because `K≥4` and `S≤S_hi`; the code additionally
  rounds `rat`, `vv`, `j` down and keeps two positive atanh terms.
- `A=τ−debit ≥ a'` verified (upper bound on `Σw_i/y_i` required by HARMONIC
  (1)); `W=τj₀/(τ−j₀)` verified as a lower bound on `W₀` via the mass
  application `w_i=z_i`, `Z=z`, `d=1−μ`, with
  `j₀=log(1+y_lo[J_lo]₊)≤log(1+z)≤log(1+z/(1−μ))` using `1−μ≤1`.
- Nonpositive-denominator rejections (`budget≤j`, `t≤j₀`, `cq≥B`, `c1≤U`,
  `E≤0`) each correspond to a genuine infeasibility (HARMONIC `J<a`, radial
  stationarity `K+1>C/Q`, `C>1`, strict left side). Confirmed.

### Code directions ([coupled_cut.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/coupled_cut.py))

Line-by-line check of both the `cpp` and `py` strings (they are identical in
logic): `s,S` are lower/upper bounds on `S`; `h0,h1` lower/upper on `h`;
`y0` lower on `y`; `c1` upper on `C`; `cq` lower on `C/Q`; `debit` rounded
down (keeps `budget` an upper bound on `a'`); `j,j0` rounded down (lower
bounds on the HARMONIC `J`s); `mass` rounded down (lower bound on `H`);
`E=mu(P,K)−l−mass` is an upper bound on `ΣwT` (all three roundings
outward); the `x₀W` subtraction `E−=md(135U/1000,w)` rounds down, keeping
`E` an upper bound; `slope≤a` and `saving≤(4−D)E−4M` are lower bounds, so
`E−=md(slope,saving)` keeps `E` above the true bracket; the final test
`md(md(cq,U+mass),md(U+L,U+L)) > mu(mu(B−U,E),L)` compares a rounded-down
LHS against a rounded-up RHS (`B−1=4.048≥K`), the correct rejection
direction. No inward rounding found.

### Constants ([verify_coupled_price.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_coupled_price.py))

All recomputed by hand: `18·4.047³=1193.09<1200`; `g/(1−g)+.009=4.046885<4.047`;
`29/(1+1/4.05)=23.26<24`; both `pk'` budget corners (`11/18` with `1+p≤19`,
`10/13` with `1+p≤14`) exceed 4.05 — and the corner evaluation is sufficient
because on the relaxation `{k'≥k₀, p≤p₀, pk'≥P₀}` the budget `R` increases in
both arguments and `pk'≥P₀` with `k'=k₀` forces `p≥p₀`; `28/5.05>5.5`;
`2.63/4.05<.65`; `d=(1+1/4.05)(.135²+5.5²/600)/48≈.00178<.009` (600 for 900
in the first finite decrement, `1200*P` for `1800*P` in the second — both
match "use 600 instead of 900"); `(30/16)·.009+1.10(.009−d)+.69d≈.02604<.0262`;
`(30/16+.69)·.009≈.023085<.0231`; `(1.10−.69)(1+1/4.05)≈.5112>.5` (gives the
`−.5r` slope); `(1+1/4.05)·.0074+min(d,e)≈.01012>.009` (so `r≥.0074` forces
`Δ≥δ`); `e^2.49>12` and `e^2.4>11` via the degree-11 Taylor sums; the shift
coefficients `(1+2.49+(13·2.49−22)/12+.0275)/4≈1.0954<1.10` and
`(1+2.4+(12·2.4−20)/9+.025)/4≈1.1007<1.11`; `(24/16+1.11)·.009=.02349≤.0235`;
`(20/16+3)·.009=.03825≤.039`; `p≥9` for `20≤S≤24` re-derived from
`p>S−1−pk'>S−11≥9`. The projected-error increments `{24:5,29:10,30:14,32:14,36:5}`
reproduce exactly the doc's `.035,.040,.024,.014,.005` over the original
`.03,.03,.01,0,0`, keyed consistently by band upper endpoint in both the py
(`hi`) and cpp (`u.Shi`) paths. `low_mass=1.43` on `24≤lo<30` is documented in
MOMENT_PRICE.md:34-40 and re-verified at the new cap via `widened('verify_band_mass.py')`.

### Edit scripts

- `edit()` asserts uniqueness of every pattern; all patterns were confirmed
  present exactly once in `startup_independent.py` / `startup_check.cpp`.
- The py and cpp edit paths were compared pair-by-pair and produce identical
  test logic. The one textual difference — py has an explicit
  `r≥.0074 → .0231` branch on `[24,30)` while cpp relies on
  `max(.0231,.0262−.5r)` — is outcome-identical because the crossover is at
  `r=.0062<.0074`.
- Disabling the `beta<U` fast acceptances (`if False and beta<U:`) only
  removes rejections, so it is conservative.
- The second-choice pairs `(price,err)` are valid projected rows; testing a
  subset of valid pairs is sound.
- [verify_cap4047.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_cap4047.py)'s
  regexes were checked at every literal site: `501`/`124` occur only at
  verify_S.py:7 and verify_projected.py:25,50,87,89, always as the cap
  numerator/denominator in consistent roles, so `4047`/`1000` is
  form-preserving; the margin slack `U·den/num` becomes `U/4.047<U/4.0403`,
  a strictly stronger test at the weaker cap (correct direction). The
  root-bound retry (decrease by `9999/10000` until `fun` passes, then re-run
  the full `verify`) re-certifies every decreased root and re-runs all strict
  checks; methodology inherited from WIDER_PRICE. `root=` paths resolve
  correctly (`parents[3]` from the file = `parents[2]` from `here`).

## Objections (nonblocking)

1. **Tie-sensitive coordinate identification is asserted, not argued**
   ([COUPLED_PRICE.md:13-17](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/COUPLED_PRICE.md:13)).
   The conversion's two primitives — posting profit `q=(1−h)/h` and first
   high record profit `p=(1−b)/y` at level `(b−μ)/y=1+L` — are equalities,
   but LIVE_BLOCK gives only "live high bid profit/F **at most** `1−c_l`".
   The load-bearing derived equality is `z=Jy`: flow cancellation gives
   `Σwt≤z/y−H`, and the doc needs `Σwt≤J−H`, which requires `z≤Jy`. If at a
   tie the record's profit were strictly below `(1−b)/y`, then `b>1−py`,
   `μ>1−(p+1+L)y`, `z>Jy`, and that step would fail. All downstream algebra
   was independently verified *given* the identification; what is missing is
   one sentence proving that at the attaining configuration (including flat
   `P₀` tie cases, under the inherited least-acceptance/adverse-shutdown
   conventions) the BRIDGE contact `d` identifies exactly with reserve
   `b=c_l` and the record profit attains `1−b`. Please cite where the
   inherited attaining-pair hypotheses prove this, or add the argument.

2. **Cutoff bound stated without derivation**
   ([COUPLED_PRICE.md:36-38](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/COUPLED_PRICE.md:36)).
   "Testing the bid b against posting below c bounds this cutoff by
   `b−α(v−b)` when `v>b`" appears in no cited note (grepped). The `v≤b` case
   is verified trivial (cutoff `≤c≤b≤b−α(v−b)`), and all downstream algebra
   (`u≤L−α(t−L)` etc.) was independently confirmed, but the `v>b` economic
   content — that bid `b`'s profit advantage over posting below `c` is
   `α(v−b)` in cutoff units — needs a derivation or a citation.

3. **`α≥L/p` skips a step**
   ([COUPLED_PRICE.md:21](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/COUPLED_PRICE.md:21)).
   "`(p+L)y≤1−h`, so `α=(1−Q)/Q≥L/p`" additionally needs `1−h≤ph`, i.e.
   `h≥1/(1+p)`, which follows from `h=(1+r)/(1+r+p)` and `r≥0` (`rp≥0`).
   True, but unstated; add the one line.

4. **`widened()` lacks the count assertions `edit()` enforces**
   ([verify_coupled_price.py:53-56](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_coupled_price.py:53)).
   A mistyped pattern would silently skip a needed modification. Verified
   harmless in this snapshot: `F(501,124)` occurs in verify_band_mass.py:3
   and verify_step_moment.py:4; `[(29,225,140)` occurs only in
   verify_step_moment.py:43, where the widening is needed (verify_band_mass.py
   hardcodes the 24–30 range, so the no-op there is correct). Recommend
   routing `widened()` through `edit()`.

## Notes (no action required)

- `x₀=0` on band `[20,24]` despite the stronger available floor `x>.185`, and
  `x₀=.135` on `[24,29]` where `.140` is available: both conservative
  (smaller `x₀` only enlarges `E`), hence sound.
- The regex comment at verify_S.py:7 becomes stale after substitution
  ("by Bellam's upper bound 0.8016" now sits next to `4047/1000`); cosmetic.
- Replay-dependent claims not independently confirmed (per tasking): witness
  excess `≥4205049/10^12` at `m=400, δ=.009`; global margins `15596358639`
  and `250381488` trillionths; startup box counts
  `6647 12145 194159 28555 6523 7323 14913 18813 23735`; PASS of the
  re-exec'd length/mass/band-mass/step-moment checkers at cap `4047/1000`.

## Reviewed snapshots

- `COUPLED_PRICE.md`: `8ae6c9b2a027b1c5ad87ef421eb98c807da1f48b0707a90e49a7f6d1f5d0bb5a`
- `coupled_cut.py`: `8bbcf258b29d87500acb85c249be50a9b6a393185e7dfcd6f36018333a9b1b1e`
- `verify_coupled_price.py`: `e08f1c09a8ace84cb02d50fa8ea05940392626c66fa66e3f04af8d8a9ef41983`
- `verify_cap4047.py`: `e2cf591808ad25cb437d5e8c1a932c846d0587fb168d703b240510dbef602d44`
