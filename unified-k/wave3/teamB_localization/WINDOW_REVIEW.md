# Review of WINDOW.md and verify_window.py

Reviewer: independent sub-agent. Prior theorems (BRIDGE, FINITE_GAP,
TANGENT_PRICE, COUPLED_PRICE, HARMONIC, THREE_LIVE, SHIFT_PRICE,
MOMENT_PRICE, FINITE_PRICE, UPPER406, CHORD_WITNESS) are taken as
hypotheses. No startup replays were run.

## 1. First-level kernel deficit — independently derived

Setup. The finite worst buyer has one unit high; nonroot occurrences
form the low measure ν of total mass H. With q = p/(1+r) the activation
profit, BRIDGE §5 gives b + q∫K(1,u)dQ(u) ≤ J. Identifying the low
measure with ν (mass H) yields

    q·Z(0) = q∫K(1,u)dν(u) ≤ J − H,

so Z(0) ≤ (J−H)/q ≤ (J_hi−M)₊/q_lo = B₀, using H ≥ M, J ≤ J_hi,
q ≥ q_lo. Derived independently; matches WINDOW.md.

Kernel difference. For u > 1+s, from K(z,u) = 1 − Ȳ(u)/Ȳ(z) and
(log Ȳ)' = −1/P with P = p constant on [1,1+s] (s ≤ L):

    K(1,u) − K(1+s,u) = (1−K(1,u))·(Ȳ(1)/Ȳ(1+s) − 1)
                      = (1−K(1,u))·(exp(s/p) − 1).

For first-level occurrences u ≥ 1+x₀, putting a = min(s,x₀):
- If s ≤ x₀, the formula holds directly with a = s.
- If s > x₀, monotonicity of K in z gives
  K(1,u) − K(1+s,u) ≥ K(1,u) − K(1+x₀,u) = (1−K(1,u))(exp(x₀/p)−1),
  valid since u ≥ 1+x₀ (the case u = 1+x₀ gives equality because
  K(1+x₀,u) = 0 by the zero extension and Ȳ(1)/Ȳ(1+x₀) = exp(x₀/p)).

Non-first-level occurrences contribute K(1,u) − K(1+s,u) ≥ 0.

First-level mass of (1−K). The first-level mass is ≥ W (HARMONIC).
Since ∫_{first-level} K(1,u)dν(u) ≤ Z(0) ≤ B₀,

    ∫_{first-level} (1−K(1,u))dν(u) ≥ W − B₀,

floored at (W−B₀)₊.

Slope bound. Summing and using exp(a/p) − 1 ≥ a/p ≥ a/P:

    Z(s) ≤ B₀ − (exp(a/p)−1)(W−B₀)₊ ≤ B₀ − min(s,x₀)(W−B₀)₊/P.

Derived independently; matches WINDOW.md. The code implements
exactly this: `slope -= md(dd(min(a,box_x),P), max(0,box_w-slope))`
where `slope` = B₀ = du(mu(max(0,mu(P,K)−l−box_mass),U+R),p),
`box_x` = x₀, `box_w` = W, `a` = cell lower s, `P` = upper p.
Both md and dd round down, so the subtraction is rounded down
(conservative for an upper bound). The coefficient is floored at
zero via `max(0, slope − dd(lam,P))` before multiplying by the cap.

Box reset. The reset `box_mass=low_mass; box_x=box_w=0` is prepended
to tangent_cut.cpp/py, which is inserted before the integral calls in
`prove`. The update `box_mass=max(low_mass,mass); box_x=x; box_w=w`
occurs inside the `if(L<=U)` block. When L_hi > 1 the block is
skipped and the defaults (band floor, zero W, zero x₀) persist,
matching WINDOW.md. Recursive bisection occurs after the integrals.
Confirmed correct for both C++ and Python paths.

## 2. Hazard debit — independently derived

For live hazards a_i ∈ [0,1): −log(1−a_i) = a_i + a_i²/2 + a_i³/3 + …
≥ a_i + a_i²/2. Summing over at most n live ranks:

    log C = Σ(−log(1−a_i)) ≥ Σa_i + Σa_i²/2.

With Σa_i ≥ z and Cauchy–Schwarz Σa_i² ≥ (Σa_i)²/n ≥ z²/n:

    log C ≥ z + z²/(2n).

The mandatory quadratic term z²/(2n) reduces the slack available for
the HARMONIC contradiction, so subtracting z_lo²/(2n) from the budget
is valid and strengthens the test. With n = 300 the code subtracts
md(z,z)/600 where z = y0·max(0, p·k − L) (a lower bound on z = Jy).
Scaling verified: md(z,z)/600 in code units equals z_math²/600 in
mathematical units. Derived independently; matches WINDOW.md.

AM-GM improvement. For m ≤ n, the function f(m) = m(exp(v/m)−1) is
decreasing in m (f'(m) < 0 for v > 0), so f(m) ≥ f(n). And
n(exp(v/n)−1) = v + v²/(2n) + v³/(6n²) + … ≥ v + v²/(2n). Hence
m(exp(v/m)−1) ≥ v + v²/(2n) for m ≤ n. Replacing the logarithmic
lower bounds j, j₀ by j + j²/600, j₀ + j₀²/600 is valid. The code
inserts `j += md(j,j)/600` before `if(budget<=j)` and similarly for
j₀. Numerically spot-checked for n=300 across m ∈ [1,300] and
v ∈ (0,2]: inequality holds. Derived independently; matches.

## 3. Box endpoints and numerical parameters — verified

All assertions in verify_window.py re-derived independently:

- exp(1.63) > 5.06: Taylor partial sum through degree 6 gives
  ≈ 5.0963 > 5.06. Confirmed.
- 5.06/(4.06·1.63−1) ≈ 0.9007 > 0.8. Confirmed.
- 1/4.06 ≈ 0.2463 > 0.24. Confirmed.
- 53/(1+1/4.06) ≈ 42.526 < 43. Confirmed.
- 2·43·4.06 ≈ 349.16 < 400. Confirmed.
- g₀/(1−g₀) ≈ 4.03788 > 4.037 = A₀ for
  g₀ = 8015037351341863/10¹⁶. Confirmed.

Parameter changes are internally consistent:
- κ = 4.052 (cap raised from 4.050 via '4050'→'4052').
- B = 1+κ = 5.052 (via '5050'→'5052' in tangent_cut).
- A₀ = 4.037 replaces 4 in lower C/Q and j bounds
  ('4*U'→'4037000000', 'dd(4*U,S)'→'dd(4037000000,S)').
- n = 300 replaces 328 ('48*328'→'48*300', '656*P'→'600*P',
  since 656 = 2·328 and 600 = 2·300).
- e = .014 replaces .012 ('120,10000'→'140,10000').
- Witness m = 258 replaces 300 ('300,g0'→'258,g0').
- Optional error increments raised so totals become
  .047, .052, .038, .028, .020 (base .03/.03/.01/0/0 plus increments
  .017/.022/.028/.028/.020), matching WINDOW.md.
- Below-24 errors: .060 (S<20), .0366 (20≤S<24), reduced to .036
  at r_lo ≥ .0106 — all match the replacements
  ('51,1000'→'60,1000', '314,10000'→'366,10000',
  '308,10000'→'360,10000', '90,10000'→'106,10000').
- Omitted shift losses .0385 (S≤30) and .035 (S≤24) match
  ('330,10000'→'385,10000', '300,10000'→'350,10000').

COUPLED_PRICE endpoint extrema. The upper C bound
max_t [B+t(1+k'_hi)]/(1+t+L_lo) and lower C/Q bound
min_t [1+A₀+t(1+k'_lo)](1+r_lo)/(t+1+r_lo) are linear fractional in t
with derivatives of constant sign (verified: derivative numerator
does not depend on t). Hence extrema over t ∈ [p_lo, P] occur at
endpoints t ∈ {p_lo, P}, justifying the two-point evaluation in the
code. The additional upper C bound (S_hi+κ)(1−h_lo)/(p_lo+L_lo)
follows from (p+L)y ≤ 1−h (COUPLED_PRICE) and C = (S+K)y. All three
bounds are combined via min/max with the old bounds retained.
Derived independently; matches WINDOW.md.

## 4. Script replacements — verified

- `patch()` uses str.replace (replace-all). Every replacement pair
  was checked against the target files: each source string occurs
  exactly the expected number of times and all occurrences should be
  replaced. No accidental over-replacement found.
- The `finite()` function's string targets ('s+4*U,h0', 'dd(4*U,S)',
  '        R0=md' / '        I R0=md', 'if budget<=j:' etc.) all
  exist exactly once in tangent_cut.py/cpp, guarded by
  `assert c.count(test)==1`.
- C++ and Python paths receive equivalent transformations (generator
  expression vs unrolled two-endpoint evaluation; `//` vs `/`;
  semicolon handling). Verified line by line.
- `box_mass,box_x,box_w` are declared via
  'static I low_mass;' → 'static I low_mass,box_mass,box_x,box_w;'
  (C++) and `global box_mass,box_x,box_w` (Python). Both are
  accessible at the insertion point inside `prove`.
- The slope modification is inserted before
  `val=min(val,mu(cap` (Python) and `value=min(value,mu(cap` (C++),
  which exist in verify_tangent_price.py's injected code. The slope
  is recomputed per cell before modification, so `box_w−slope` always
  uses the fresh B₀, not a stale value.
- Module attribute mutation order is correct: tangent_cut.cpp/py are
  modified (5050→5052, then `finite()`, then box reset) before
  verify_tangent_price.py is exec'd, and verify_tangent_price.py
  imports tangent_cut as coupled_cut, picking up all modifications.
- The exec of verify_cap4050.py with '4050'→'4052' changes the cap
  consistently. The filename retains '4050' (cosmetic only).

## 5. Findings

No mathematical errors found. The first-level kernel deficit, hazard
debit, AM-GM improvement, box endpoints, and script replacements all
derive independently and match the implementation.

Minor observations (non-blocking):

1. The file verify_cap4050.py is exec'd with cap 4052 after patching;
   the filename no longer reflects the cap. Cosmetic only.
2. The slope B₀ is recomputed inside the cell loop for every cell
   although it does not depend on the cell index. Redundant but
   correct; the per-cell recomputation guarantees `box_w−slope` uses
   the unmodified B₀.
3. The `patch()` replace-all semantics are safe for the current pair
   list but would be fragile if a future edit introduced a source
   string that appears in an context where replacement is unwanted.
   The existing `assert s.count(a)==1` guard in verify_tangent_price.py's
   own `edit()` is stricter; verify_window.py's `patch()` only checks
   presence, not uniqueness. All current pairs were manually verified
   to have the intended replacement count.

## 6. Objections

None. The derivations are sound, the numerical assertions hold, the
script replacements target the intended code locations, and the
rounding directions are conservative throughout.
