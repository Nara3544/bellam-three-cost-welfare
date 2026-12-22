# Independent review of INITIAL_RATIO.md and verify_182.py

**Verdict.** No soundness error found. The initial-kernel-credit argument
re-derives cleanly from BRIDGE (1) and the stated box hypotheses; every
rounding and comparison direction in the inserted checker block is
conservative; all replacement counts in verify_182.py verify statically
against the current sources; and every numerical parameter in the note maps
to a code change (the error figures are totals = base ε + added dict value,
matching the DUAL_GAP.md convention). Seven observations are recorded (§6);
the most substantive are O1 (one undocumented constant change, .050→.059 on
a legacy assert) and O4 (five replacements in verify_182.py carry no count
assert, unlike the rest of the script). Per instruction I did not run the
replay: the minimum margin, chord excess and box counts are unverified by me.

## Scope and method

Reviewed INITIAL_RATIO.md and verify_182.py against BRIDGE.md and
STARTUP.md (continuous/global), WINDOW.md, TANGENT_PRICE.md,
QUARTER_PROJECTED.md, DUAL_GAP.md, FINITE_GAP.md, verify_mean_gap.py,
verify_191.py, verify_tangent_price.py, verify_cap4050.py,
continuous/global/verify_projected.py, startup_independent.py and
startup_check.cpp. All algebra re-derived symbolically. All replacement
counts checked statically (string counts only; no exec of the verification,
no compile, no replay). Helper semantics inferred from usage and consistent
at every call site examined: mu=mul-up, md=mul-down, du=div-up, dd=div-down,
up/cu=ceil-div.

## 1. Initial kernel credit — independently re-derived (verified)

1. **Pointwise inequality.** For 0≤a<q and p≥q>0:
   1/(q−a) − 1/p ≥ a/p². Clearing denominators (p²(q−a)>0) gives
   p(p−q+a) ≥ a(q−a), i.e. (p−q)(p+a)+a² ≥ 0, true since p≥q, a≥0. ✓
   This is the step behind "∫_z^u (1/P₀−1/P) ≥ ∫_s^x₀ a/p² da".
2. **Integral chain.** With z=1+s, u≥1+x₀ (first-level occurrences),
   P₀(1+a)=q−a and P(1+a)=p on [s,x₀], and 1/P₀−1/P ≥ 0 beyond x₀
   (P≥P₀ pointwise since P is a running max):
   ∫_z^u(1/P₀−1/P) ≥ ∫_s^{x₀} a/p² da = (x₀²−s²)/(2p²)
   ≥ (x₀²−b²)/(2p_hi²) = t for s≤b and p≤p_hi. ✓ Matches the note,
   including the cell-endpoint use of b.
3. **Ratio bound.** BRIDGE (1) gives Y(ζ)/Ȳ(ζ)=exp∫_ζ^S(1/P₀−1/P), hence
   Y(u)/Y(z) = exp(−∫_z^u(1/P₀−1/P))·Ȳ(u)/Ȳ(z)
   ≤ (1−K(z,u))·e^{−t} ≤ (1−K(z,u))/(1+t), using K(z,u)=1−Ȳ(u)/Ȳ(z)
   (BRIDGE §2) and e^t≥1+t. Therefore
   1−Y(u)/Y(z) ≥ 1−(1−K)/(1+t) = (K+t)/(1+t) = K+(1−K)·t/(1+t),
   which is exactly the note's "P₀(z)K(z,u)+P₀(z)(1−K(z,u))t/(1+t)
   by exp(t)≥1+t". ✓
4. **Aggregation to V.** Original gain ≥ z+P₀(z)(1−Y(u)/Y(z)) (BRIDGE §3:
   posting profit available, surplus ≥ z); projected gain =
   z+P(z)K(z,u) (BRIDGE §2). Deficit ≤ gK − P₀(z)(1−K(z,u))τ with
   τ=t/(1+t). With P₀(z)=q−s ≥ q_lo−b (s≤b on the cell),
   1−K(z,u) ≥ 1−K(1,u) (BRIDGE §5: K(1,u)≥K(z,u)), and WINDOW's
   first-level integral of 1−K(1,u) ≥ (W−B₀)₊, the aggregate improvement
   is ≥ V=(q_lo−b)₊(W−B₀)₊τ. ✓ Matches the note's V exactly.
5. **Slope-reduction validity (the normalization step).** The cell bound
   has the form cap·max(0, slope−price) (FINITE_GAP/WINDOW normalization;
   code: val=min(val,mu(cap,max(0,slope−dd(lam,P))))). In both
   startup_independent.py (`cap=del_+up(L*(2*i+1),2*N)`) and
   startup_check.cpp:90 (`I cap=del+cu(L*(2*i+1),2*N)`), cap = d + cell
   midpoint ≤ del_+top = d+b, since the midpoint never exceeds the upper
   cell edge. Reducing slope by V/(d+b) therefore reduces the code bound
   by cap·V/(d+b) ≤ V, so the new bound still dominates the true deficit
   (which improved by the full V). When the reduced slope net of price is
   negative, the code's max(0,·) yields 0, valid because the old bound was
   then ≤ cap·V/(d+b) ≤ V — precisely the note's "If the reduced slope is
   negative, zero is already a valid upper bound on the low term after
   subtracting the price". The note's "conservative since g is
   nonnegative" corresponds to the direction step V·g/(d+b) ≤ V, which
   needs 0≤g≤d+b (g≤p−q+s≤d+b by BRIDGE (5)). ✓
6. **Hypotheses taken as box validation (not re-derivable from the cited
   notes alone):** (i) P₀(1+a)=q−a on [0,x₀) — supported by FINITE_GAP's
   "on each inter-cost level interval P₀ has slope −1" plus absence of
   cost atoms below 1+x₀; since P₀=Y/x≥0, a consistent box then has
   q≥x₀ automatically, so step 1's q−a>0 holds (see O6); (ii) P=p on
   [0,x₀) — BRIDGE §5, requiring x₀≤L; TANGENT_PRICE restricts to
   L_hi≤1 and rejects x₀>D, so this holds whenever x₀>0 is used
   (WINDOW zeroes W and x₀ when L_hi>1).

## 2. Code implementation of the credit (verified)

Symbol mapping, note → code (both languages):

| note | Python (startup_independent.py) | C++ (startup_check.cpp) |
|---|---|---|
| x₀ | box_x (global, set per box by the tangent_cut injection) | same |
| b (upper s endpoint) | top=up(L*(i+1),N) | top=cu(L*(i+1),N) (:88) |
| d (upper bound on p−q) | del_=du(mu(P,R),U+R) (:43) | del=du(mu(P,R),U+R) (:82) |
| q_lo | dd(p,U+R) (p/(U+R) ≈ p/(1+r) = q) | same |
| p_hi | P | P |
| t | cost=dd(md(box_x−top,box_x+top),2*mu(P,P)) = ⌊(x₀²−b²)/(2P²)⌋ | same |
| τ=t/(1+t) | dd(cost,U+cost) | same |
| (W−B₀)₊ | spare=max(0,box_w−slope), stored before either subtraction | same |
| V/(d+b) | dd(save,del_+top), save=md(md(spare,max(0,dd(p,U+R)−top)),dd(cost,U+cost)) | dd(save,del+top) |

del_ = ⌈P·R/(U+R)⌉ ≈ p·r/(1+r) = p−q confirms d's role; dd(p,U+R) ≈ q
confirms q_lo's role. The condition `top<box_x and del_+top>0` matches
the note's b<x₀ and d+b>0 exactly; it also avoids division by zero
(del_+top=0 only when both vanish) and skips the credit precisely when
t≤0. ✓

Directions, all conservative:
- Every rounding in the block is down (dd/md), so the saving is
  underestimated and slope — an upper bound on the kernel coefficient —
  stays conservative (the bound cap·max(0,slope−price) grows with slope).
- spare is stored before the WINDOW subtraction, underestimating
  (W−B₀)₊ relative to the post-subtraction value; matches the note's
  "stores spare before either slope subtraction and rounds both savings
  down" (WINDOW's saving md(dd(...),...) also floors twice). ✓
- Python/C++ parity: identical structure; del_ vs del (Python keyword),
  max vs max<I>. The block is inserted between the slope initialization
  and the val/value=min line, where all referenced locals (a, top,
  del_/del, cap, lam, p, P, U, R, K, l) and globals (box_x, box_w,
  low_mass) are in scope (checked against startup_independent.py:43–57
  and startup_check.cpp:82–97). verify_182 adds no new global-lifetime
  requirement: box_x/box_w were already read by WINDOW's subtraction at
  the same point. Any indentation error would fail loudly at exec time.

## 3. Normalizations (verified against code)

All 22 loop replacements, the 3 post-loop replacements, both slope-block
keys, `    return src`, and the exec-env injection reproduce their
asserted counts against the current verify_mean_gap.py (static check).
Parameter mapping, note → code:

- **κ=4.058**: '4055'→'4058' (common pair; drives verify_cap4050.py's
  odds re.sub 501→4058 and verify_tangent_price.py's F(501,124)→
  F(4058,1000)); also '5055'→'5058' ×2 (tangent_cut's e^k bound
  1+A_+=5.058 per BRIDGE (10)) — the latter is not mentioned in the
  note (O2).
- **δ≤.020**: '170,10000'→'200,10000' (the delta=F(120,10000) site) and
  '17000000'→'20000000' (via the pair; 4 target sites in
  verify_tangent_price.py).
- **n=190**: '226'→'190' ×3 (48*328→48*190 AM-GM count, the 226*md
  live-rank bound, one comment); '452'→'380' ×4 (2n, consistent).
- **m=181**: '213,g0'→'181,g0' (the witness(300,g0…) site).
- **Floors .086/.074/.067**: scale()'s
  '42:87,48:75,54:67'→'42:86,48:74,54:67' on the floors dict literal in
  verify_tangent_price.py; the floors multiplier ([hi]*U//1000,
  expr*U/1000) is deliberately not rescaled, so 86→.086, 74→.074,
  67→.067. ✓ Matches the note, including "54 remains .067".
- **Shift allowances .055/.0501**: '47000000'→'55000000' ×2 (the factor
  formulas) plus '470,10000'→'550,10000' (the F(330,10000) assert site);
  '425,10000'→'501,10000' (the F(300,10000) assert site).
- **Below 24 (.085 / .0522 / .0514 at r_lo≥.0157)**:
  '73,1000'→'85,1000' + '73000000'→'85000000'; '444,10000'→'522,10000'
  + '44400000'→'52200000'; '437,10000'→'514,10000' +
  '43700000'→'51400000'; threshold '133,10000'→'157,10000' +
  '13300000'→'15700000' (with the F()/'>= ' prefixes, §4).
- **Optional errors**: the code dict {24:2633, 29:3378, 30:3975,
  32:4074, 36:3114} (Python literal and C++ ternary) is in 1e-5 units
  after scale()'s multiplier change (§5), i.e. added errors
  .02633/.03378/.03975/.04074/.03114. The note's
  .05633/.06378/.04975/.04074/.03114 are the totals after adding the
  BANDS base ε = .03/.03/.01/0/0 (verify_projected.py:8 stores
  100·ε; margin applies eps*(Q//100) = εQ). All five totals match the
  note exactly. Same convention as DUAL_GAP.md ("PROJECTED errors" =
  totals); see O3.
- **QUARTER_PROJECTED reuse**: refine() is character-identical to
  verify_191.py's (four equal sub-intervals for U≤36Q, boundaries
  rounded down via //n, midpoint insertion with a 16-step binary search,
  k doubled when split); scale() differs only by the added floor line
  (diff verified). "Use QUARTER_PROJECTED with κ=4.058, δ≤.020, n=190,
  m=181" is accurate.
- **Undocumented change**: '500,10000'→'590,10000' moves the legacy
  assert bound F(351,10000)→F(590,10000) (.050→.059) in
  verify_tangent_price.py — not mentioned in the note (O1).

## 4. Code directions (verified)

- No replacement string collides with an unintended site; the count
  asserts would raise otherwise. The three '226' sites and four '452'
  sites in verify_mean_gap.py were each identified (comment, 48*226,
  226*md; two finite() divisors, two pair b-sides) and all are intended.
- The F(90,10000) / '>=9000000' prefixes (inherited from verify_191.py)
  stop the old .009 threshold literals from matching inside larger
  constants. For 182 (δ=.020) no new constant actually contains those
  substrings, so the prefixes are preventive rather than load-bearing
  here, but they still perform the intended replacements:
  'F(90,10000)' at verify_tangent_price.py:54 and 'r>=9000000' at :83,
  :104, with the repeats entry updated to '>=9000000':2 (count 2
  verified).
- refine() directions: p only ever decreases from the original mesh
  value (clamp p≤low−t, then ×9999/10000 decay) — conservative, since p
  is a certified floor that credits total in check()
  (total+=up(area2,2*pn)); the midpoint binary search accepts only
  values that passed env['root'] (maximal certified credit, still
  valid); sub-band edges u=L+(U−L)*r//n end exactly at U for r=n, so
  verify()'s band-tiling asserts (L==cap*Q) are preserved; the low
  tracking (out[-1][0], else 20Q) matches verify()'s L threading and
  check()'s root(L,t[i],p[i]) calls; root's argument order
  (low, t, p) matches the original fun(p,t,row[2]) convention.
- The BRIDGE (7) cell bound is untouched: no replacement string matches
  it, and the count asserts would have caught collateral hits. ✓

## 5. Cap changes (verified)

- scale() changes the error-dict multipliers Q//1000→Q//100000
  (verify_cap4050.py) and U//1000→U//100000, U/1000→U/100000
  (verify_tangent_price.py, Python dict and C++ ternary): error-dict
  units go from 1e-3 to 1e-5, which is what permits the five-decimal
  added errors. The floors multiplier is deliberately not touched.
  Neither INITIAL_RATIO.md nor QUARTER_PROJECTED.md calls out this
  multiplier change explicitly (O5).
- scale() truncates verify_cap4050.py at '    fun=env.get(' and replaces
  the tail (the in-place root-repair loop and env['verify'](data)) with
  env['verify'](refine(data,env)). The comment "Build directly from the
  original mesh, before old root repairs" is accurate: data= is defined
  before the cut, env['root'] exists in verify_projected.py (:18), and
  refine is injected into exactly that exec's globals via the
  "common),{'__file__':__file__}" replacement (count 1 verified); the
  verify_tangent_price.py exec needs no refine (its scale branch never
  calls it).
- The floor replacement propagates consistently to both languages:
  scale() rewrites the floors dict literal in verify_tangent_price.py's
  source, and both repr(floors) (Python band table) and expr (C++
  ternary) are built from that dict at runtime.

## 6. Observations

- **O1 (documentation).** The .050→.059 change (F(351,10000)→
  F(590,10000), a legacy linear-bound assert in verify_tangent_price.py)
  is not mentioned in INITIAL_RATIO.md. Presumably required to keep the
  assert true under δ=.020, but it is a constant change the note does
  not list.
- **O2 (documentation).** '5055'→'5058' (the e^k≤1+A_+ bound tracking
  κ=4.058, BRIDGE (10)) is not mentioned in the note.
- **O3 (documentation clarity).** The note's "optional errors" are
  totals (base ε + added); the code literals are the added parts at
  1e-5. Verified consistent (§3), but a reader comparing literals to
  the note sees 2633 vs .05633. Recommend an added/total table like
  QUARTER_PROJECTED.md's:
  band 24: .02633+.03=.05633; 29: .03378+.03=.06378; 30: .03975+.01=
  .04975; 32: .04074+0=.04074; 36: .03114+0=.03114.
- **O4 (robustness).** Five replacements in verify_182.py carry no count
  assert, unlike every loop pair and the slope keys: scale()'s floor
  replacement, the three post-loop prefix replacements, and the
  refine-injection replacement. All were verified present statically
  (counts 1,1,1,1,1; the floor literal count is 0 in
  verify_cap4050.py, harmless there). A silent no-op would contradict
  the note without raising any error.
- **O5 (robustness).** refine()'s repair loop lacks the original
  verify_cap4050.py loop's 100-iteration cap and RuntimeError; it
  degrades to p=0 silently. p=0 is skipped by check()'s root call and
  is a trivially valid floor, and for rows at/below the distinguished
  index check() asserts pn>0 / p[k]>0 (loud failure); above k with
  C2==0 it can pass silently. Inherited unchanged from verify_191.py.
- **O6 (implicit hypothesis).** Neither the note nor the code states
  q>x₀ (equivalently P₀>0 on [0,x₀)), which step 1 of §1 uses. It
  follows from P₀=Y/x≥0 with slope −1 on an atom-free interval, but is
  worth stating explicitly.
- **O7 (unverified outputs).** "Minimum PROJECTED margin 2046888
  trillionths", "chord excess 22041217 trillionths" and the nine C++
  box counts (5809 9817 1061389 387393 301981 62959 12603 15215 18247)
  are run outputs; not replayed per instruction. Their formats are
  consistent with verify()'s "Least strict margin (units of 1/10^12)"
  output and the nine-band convention of the preceding notes
  (WINDOW, TANGENT_PRICE, QUARTER_PROJECTED, DUAL_GAP).

## Conclusion

The initial kernel credit is mathematically valid as stated, the checker
implements it with conservative directions in both languages, the
normalization (cap ≤ d+b) that makes the V/(d+b) slope reduction sound
holds in the actual cell loop, and all documented parameters map to
verified code changes. The findings are documentation gaps (O1–O3) and
robustness gaps in the meta-patching (O4–O5), plus outputs I did not
replay (O7). No git mutations were made; only this file was written.
