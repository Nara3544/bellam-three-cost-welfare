# Independent review of PROJECTED_MASS.md and projected_mass.py

**Verdict.** No mathematical or substitution error found. The
source-to-source transformation in projected_mass.py was simulated
statically against both generated examples (/tmp/mass121.cpp,
/tmp/mass121.py); every count assertion, string replacement
(`//`→`/`, `del_`→`del`, `max(`→`max<I>(`), and the anchor
splice producing `j+code+anchor['el(k)'→'massfloor']` matches the
generated output byte-for-byte in the modified region. The guard
proof is valid in both cases (Δ>D and Δ≤D). The `lm` multiplication
by `massfloor` in place of `el(k)` is sound: `lm` feeds only
subtraction/comparison sites in `optimize` and `slope−dd(lam,P)`
where a lower bound on `lm` yields an upper bound on the integral
sum — the correct direction for the exclusion test. Three
objections are recorded (§5): O1 the 4.037 constant is decoupled
from A (4.068 in mass121.cpp, 4.05 in startup_check.cpp) and
undocumented in PROJECTED_MASS.md; O2 the `xp>=massfloor` check is
an optimization whose rounding could in principle skip a marginally
better trial (sound but undocumented); O3 runtime results not
replayed per instruction. The /tmp/mass121.log shows all nine bands
PASS but I did not re-run the binary.

## Scope and method

Reviewed: PROJECTED_MASS.md and projected_mass.py against
LIVE_GAP.md, live_gap.py, verify_live_gap.py, continuous/global/
BRIDGE.md, continuous/global/startup_check.cpp (the pre-live_gap
base), and the generated examples /tmp/mass121.cpp and
/tmp/mass121.py (with /tmp/mass121.log). Method: static simulation
only — the strengthen() transformation was executed as string
operations on a reconstructed input matching the asserted patterns;
no exec of the result, no verification replay, no long runs.

## 1. Transformation correctness (projected_mass.py) — verified

1. **Count assertions.** `source.count(old)==1`,
   `source.count(anchor)==1`, `source.count(j)==1` all match the
   generated examples' pre-image. The `old` pattern
   `md(dd(md(J,J),244*P),U+dd(2*J,366*P))` (m=122, n=124) appears
   exactly once as the live_gap.py inner expression; the anchor
   `I base=md(price,el(k))` (C++) / `base=md(price,el(k))` (Python)
   appears exactly once; the J declaration appears exactly once. ✓
2. **Replacement order is safe.** The return chain
   `source.replace(j,'').replace(old,'tail').replace(anchor,
   j+code+anchor.replace('el(k)','massfloor'))` first strips the
   standalone J declaration, then replaces the old tail expression
   with the identifier `tail`, then splices `j+code+modified_anchor`
   at the anchor site. Because `code` (which embeds `old` as
   `tail=<old>`) is built before the chain and inserted only in the
   final step, the `old`→`tail` replacement cannot affect the
   `code` payload. The final result has `old` appearing exactly
   once — as the initializer of `tail` inside `code` — and `tail`
   appearing at the original RHS site. Matches /tmp/mass121.cpp:86-95
   and /tmp/mass121.py:46-56 exactly. ✓
3. **C++ string replacements are correct for these inputs.**
   `.replace('//','/')` converts `U//3`→`U/3`, `U//5`→`U/5`,
   `U//7`→`U/7`, and `//244`→`/244`; no step value contains a `//`
   that should survive. `.replace('del_','del')` correctly maps the
   Python-safe identifier to the C++ variable `del` declared at
   mass121.cpp:84. `.replace('max(','max<I>(')` handles the two
   `max(` sites (in `tlog` and `candidate`); no step value contains
   a pre-existing `max<I>(` that would be double-wrapped, and no
   nested `max(` exists in any step value. ✓
4. **Python branch needs no replacements.** The Python steps use
   `//` (correct floor division), `del_` (correct, `del` is a
   keyword), and bare `max(` (correct Python builtin). Matches
   /tmp/mass121.py:47-54 exactly. ✓
5. **Anchor splice preserves the trailing `, lm=...`.** The anchor
   is only `I base=md(price,el(k))` — the `, lm=md(base,U+dd(U,qhi));`
   tail is outside the match and survives the splice, producing
   `I base=md(price,massfloor), lm=md(base,U+dd(U,qhi));` as seen
   at mass121.cpp:95. ✓

## 2. Guard proof — both cases verified

**Case Δ>D.** The test computes
`limit = mu(xp, R+mu(U+du(U,qlow), du(mu(L,del+L),qlow-L)+candidate))`
with every operation rounding up (`mu`, `du`) and `xp`, `candidate`
rounded down (`dd`, `md`). The doc states "all test operations
round up, treating X and C as the exact chosen constants." Since
`xp`≤X and `candidate`≤C (both rounded down), and every other
operation rounds up, `limit` is an upper bound on
`X·[R+(1+1/q_low)(L_hi(del+L_hi)/(q_low−L_hi)+C)]`. If
`limit≤dcut`(=D), then
`Δ > D ≥ limit ≥ X·[r+(1+1/q)(I+C)]`
(using R≥r, q_low≤q⇒1/q_low≥1/q, L_hi≥L, del≥p−q, and
`I≤L(p−q+L)/(q−L)≤L_hi(del+L_hi)/(q_low−L_hi)` by monotonicity of
`f(L,del,q)=L(del+L)/(q−L)` in each argument — ∂f/∂L>0,
∂f/∂del>0, ∂f/∂q<0 on the domain). The inequality
`Δ≥X[r+(1+1/q)(I+C)]` holds directly. ✓

**Case Δ≤D.** The projected-mass argument gives
`barX ≥ 1+(pk'+4.037−D)/(1+p)` (from `barH=(1+p)barX`,
`H=S+A`, `S=1+p(1+k)`, `Δ=H−barH≤D`). The code computes
`xp=U+dd(md(P,k)+4037000000−dcut, U+P)` using upper P and lower k.
Since `k'≤1.63<4.037−D` for all trial D∈{.10,.25,.50,1}
(max D=1 gives 4.037−1=3.037>1.63), the function
`f(p)=(pk+C)/(1+p)` is decreasing in p (∂f/∂p=(k−C)/(1+p)²<0),
so upper P gives a lower bound; lower k gives a lower bound.
Thus `xp`≤barX. By LIVE_GAP, `Δ≥barX[r+(1+1/q)(I+pT)]` and
`candidate=max(tail,extra)` is a lower bound on pT (both `tail`
from live_gap.py and `extra=p·tlog²/(2m)` from the projected
argument are lower bounds on pT). Hence
`Δ≥barX[r+(1+1/q)(I+pT)]≥xp[r+(1+1/q)(I+candidate)]`. ✓

**Guard `qlow>L+U/100`.** `qlow=dd(p,U+R)` is a lower bound on
`q=p/(1+r)` (lower p, upper R, rounded down). `L` is the box upper
bound. The guard ensures `q−L≥qlow−L_hi>0.01>0`, so the denominator
`qlow−L` in `du(mu(L,del+L),qlow−L)` is positive (satisfying
`du`'s `y>0` precondition) and the bound
`I≤L(p−q+L)/(q−L)` is valid (requires `q>s` for all `s∈[0,L]`). ✓

**I bound derivation.** From BRIDGE (5), `g(1+s)≤p−q+s` and
`p−g≥q−s`. The integrand `g/(p−g)≤(p−q+s)/(q−s)` is increasing in
s (derivative `(p)/(q−s)²>0`), so
`I=∫₀ᴸ g/(p−g)ds ≤ L·(p−q+L)/(q−L)`. ✓ Matches PROJECTED_MASS.md.

**Trial ordering.** D values ascend {.10,.25,.50,1}; `xp` decreases
as D increases (numerator `pk+4.037−D` shrinks). The `break` at
first success takes the largest achievable `xp`, which also
maximizes `tlog` (monotone in `xp`) and thus `extra`. Greedy
first-success is optimal for both `massfloor` and `tail`. ✓

## 3. The `lm` multiplication — verified sound

In the generated code, `lm=md(base,U+dd(U,qhi))` with
`base=md(price,massfloor)` replaces the original
`base=md(price,el(k))`. The question is whether substituting
`massfloor` (a lower bound on `barX`) for `el(k)` (a lower bound
on `e^k`) in the `lm` factor is valid.

`lm` has exactly one use site (mass121.cpp:108):
`lam=dd(md(lm,md(U+a,U+a)),corr)`. All operations are monotonic
in `lm`, so `lm_code≤lm_true` implies `lam_code≤lam_true`.

`lam` is used at exactly three sites:
1. `optimize(...,lam)` (mass121.cpp:109) — inside `optimize`:
   - `mu(beta,p)<=lam` (line 72): larger `lam` makes early-return-0
     more likely. Since `lam_code≤lam_true`, code returning 0
     implies the true condition also holds. Sound. ✓
   - `mu(su(mu(lam,p)),d+cap)` (line 73): `lam_code≤lam_true`
     makes the RHS smaller, the `>` test easier to pass. Code
     taking the cap branch implies the true condition holds. Sound. ✓
   - `−dd(lam,p−cap)` (line 74) and `−sd(lam)` (line 77): `lam`
     is subtracted; `lam_code≤lam_true` gives a larger result,
     which is the upper-bound direction. Sound. ✓
2. `slope−dd(lam,P)` (mass121.cpp:118): `lam` subtracted; same
   upper-bound direction. Sound. ✓

Now `lm_code≤lm_true`: `massfloor≤barX` (guarded by the trial test,
§2) and `qhi=du(P,U+r)≥q` (upper P, lower r, rounded up), so
`dd(U,qhi)≤dd(U,q)` and `U+dd(U,qhi)≤U+dd(U,q)`. With
`base=md(price,massfloor)≤md(price,barX)`, monotonicity of `md`
gives `lm_code≤lm_true`. ✓

The original code used `el(k)` (lower bound on `e^k`). Since
`barX≥e^k` (LIVE_GAP.md: `barX≥exp(k')`), `massfloor` can exceed
`el(k)`, giving a larger `lm` — but still `≤lm_true`. The direction
is always safe because every use of `lam` is in a subtraction or a
comparison where smaller-is-conservative. ✓

## 4. Rounding-direction audit of the new code block

| Quantity | Formula | Direction | Required | ✓ |
|---|---|---|---|---|
| `xp` | `U+dd(md(P,k)+4037−D, U+P)` | down (`dd`,`md`) | lower bound on barX | ✓ |
| `wlog` | `dd(xp−U,xp+U)` | down | lower bound on (X−1)/(X+1) | ✓ |
| `vlog` | `md(wlog,wlog)` | down | lower bound on w² | ✓ |
| `tlog` | `max(0, 2·md(wlog, U+md(vlog, U/3+...)) − du(L,p))` | log part down, `du(L,p)` up | lower bound on (log X−L/p)₊ | ✓ |
| `extra` | `md(p,md(tlog,tlog))/244` | down | lower bound on p·t²/(2m) | ✓ |
| `candidate` | `max(tail,extra)` | both lower bounds | lower bound on pT | ✓ |
| `limit` | `mu(xp, R+mu(U+du(U,qlow), du(mu(L,del+L),qlow−L)+candidate))` | all up (`mu`,`du`) | upper bound on test expr | ✓ |

The atanh series `2(w + w³/3 + w⁵/5 + w⁷/7)` uses only the first
four positive terms, all rounded down via `md`; since every term of
`2atanh(w)` is positive for `w≥0`, the truncated sum is a lower
bound on `log X`. Subtracting `du(L,p)` (rounded up) preserves the
lower-bound direction. Matches PROJECTED_MASS.md: "first four
positive terms of 2atanh((X−1)/(X+1)), rounded down, and subtracts
an upper bound on L/p." ✓

The `extra` divisor `244=2m` (m=n−2=122, n=124) matches the doc's
`pT≥p t²/(2m)`. The integer division `/244` (C++) and `//244`
(Python) both round down. ✓

## 5. Objections

**O1 (documentation gap, minor).** The constant 4.037
(`4037000000`) used in `xp=U+dd(md(P,k)+4037000000−dcut,U+P)` is
decoupled from `A` (4.068 in mass121.cpp, 4.05 in the original
startup_check.cpp). PROJECTED_MASS.md states the formula with
`4.037−D` but does not justify why 4.037 ≤ A. The substitution is
sound because `barX≥1+(pk+A−D)/(1+p)` and using a smaller constant
gives a smaller (conservative) lower bound — but only if
`4.037≤A` actually holds. In both generated and original code
A≥4.05>4.037, so the bound is valid, but the doc should state
"4.037 is a lower bound on A" explicitly. The same decoupling
pattern was flagged in QUARTER_PROJECTED_REVIEW.md O2 for κ/A;
this is a new instance.

**O2 (optimization transparency, minor).** The acceptance condition
`xp>=massfloor` compares two rounded-down values. Rounding could
cause a trial with marginally larger true X to be rejected because
its rounded-down `xp` falls below the rounded-down `massfloor`.
This is sound (the kept value is still a valid lower bound) but is
an optimization choice not mentioned in PROJECTED_MASS.md. The doc
says "We use the trial only when X is at least the previous rounded
exponential floor" — this matches the code, but the rounding
interaction is not discussed.

**O3 (unverified runtime claims).** Per instruction no replay was
run. /tmp/mass121.log shows all nine bands PASS
(boxes: 7571/10635/1057071/532685/537571/10707/12557/12493/14897;
depths 25–48) and the Mach-O binary /tmp/mass121 exists, but I did
not execute it or the Python version. The box counts, cell counts,
and PASS results are unverified by me.

## 6. Minor observations (sound, gated)

1. The `dd` call in `xp=U+dd(md(P,k)+4037000000−dcut,U+P)` requires
   its first argument nonnegative. With P≥0.8·U, k≥0.24·U (box
   bounds), `md(P,k)≥0.192·U` and `4037000000−dcut≥3037000000` (max
   dcut=10⁹), the sum is ≥3.229·10⁹>0. The guard is satisfied on
   the entire box domain; no runtime `require` failure is possible
   from this site. ✓
2. `wlog=dd(xp−U,xp+U)` requires `xp−U≥0`. Since `xp=U+dd(...)`
   and `dd` returns nonnegative, `xp≥U` always. When `xp=U`
   (degenerate trial), `wlog=0`, `tlog=0`, `extra=0`,
   `candidate=tail` — the trial is a no-op and cannot cause a
   division by zero or domain error downstream. ✓
3. The `del_`→`del` replacement in the C++ branch is load-bearing:
   without it the generated C++ would reference an undeclared
   identifier `del_`. The replacement is correct because the C++
   source declares `del` (mass121.cpp:84) and the Python source
   declares `del_` (mass121.py:44, avoiding the keyword). ✓
4. The Python `for...else` construct in mass121.py's prove() loop
   (lines ~155-162) has no direct C++ counterpart — the C++ uses
   `if(low==target)` after the loop. These are semantically
   equivalent when `target≥110000000` (the loop range is nonempty),
   but differ when `target<110000000`: Python's `else` executes on
   an empty range, C++'s `if(low==target)` does not (low initialized
   to `lam`). This is outside the projected_mass.py modification
   region but is a latent Python/C++ divergence in the generated
   examples. Not introduced by projected_mass.py.
