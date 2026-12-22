# Uniform bounds review: ORDER_SPLIT.md lines 49–85

**Question (from thread 7e60c247).** Independently derive the four uniform
bounds used in [ORDER_SPLIT.md](../../wave3/teamB_localization/ORDER_SPLIT.md)
lines 49–85 — `n_j/K ≤ nmax`, `W ≤ w`, `e ≤ m`, and the nonroot bracket —
from the original definitions, including ties and applicability at every
finite `k ≥ 110`; verify each use in the drop-110 C++
([../drop-110/verify_order_split_drop_110.cpp](../drop-110/verify_order_split_drop_110.cpp));
give proofs or exact gaps. This is the review item left open by
[../positivity-bridge/README.md](../positivity-bridge/README.md) §5.1
("uniform analytic validity of the ORDER_SPLIT bounds … not independently
reviewed line-by-line").

**Verdict.** All four bounds are **proved** below from the original
definitions, with every step either re-derived here or cited to a specific
original fact. The derivations are algebraic in the tree quantities and
contain **no dependence on the hazard count** `m = k−1`; the only
`k`-dependent inputs are the chamber premises (valid for all `k ≥ 8`, hence
all `k ≥ 110`) and the odds cap `κ_k < 4071/1000` (exact for every
`k ≥ 110`, drop-110 README §4). Every use in the drop-110 C++ was checked
and is in the sound direction. Ties are handled explicitly (§6). The
residual items are cited-but-not-rederived original facts, listed exactly
in §8 — no unsupported inference was found in lines 49–85 itself.

| Bound | ORDER_SPLIT line | Status |
| --- | --- | --- |
| `n_j/K ≤ nmax = 1+(P²/2+Ph−d)/V` | 65, 77–78 | Proved (§3) |
| `W ≤ w = [H−u/r−log(1+(P−u)/R)−b₀y/V]₊` | 64, 81 | Proved (§4) |
| `e ≤ m = min(A−rH, T−U₀log(1+T/(U₀+ε)))` | 51 | Proved (§5) |
| nonroot bracket/`K` `≤ y−QαN+bpl` | 79–80 | Proved (§7) |
| chain to (2) and (3) | 67–75, 81–86 | Proved (§7) |

---

## 1. Setting and original definitions used

Setting (ORDER_SPLIT lines 3–7): FULL_ORDER, first drop at `j`
(`Y_1=…=Y_{j−1}=x > Y_j ≥ … ≥ Y_m`, ordered), `P=Σ_{i<j}a_i`,
`D=r+P`, `b=a_j`, `y=Y_j/x=1−h`, `V=D+h`, `U=V+by`, `d=δ/K`,
`f=1−P ≤ Q=P_{j−1}`, `0<h≤ε=.15`, `.03(1+r)<P<.17(1+r)`.

Original files cited: [FIRST_GLOBAL.md](../../wave3/teamB_localization/FIRST_GLOBAL.md)
(notation `A,r,u,R,H,a,C,δ,K`, flow identities, `δ<Kr`, `δ≥A²/2`),
[ORDER_ROWS.md](../../wave3/teamB_localization/ORDER_ROWS.md) (parent set,
`W,e`, flow `e=t−UW`, root rectangles, eqs. (1)–(2), `B_v≤(1−Q)n_j`,
`n_j≥N`, `p_j≤p`),
[HAZARD_ROWS.md](../../wave3/teamB_localization/HAZARD_ROWS.md)
(`n_i≤n_j≤n(v)`, nonnegative lower slopes, `Σ_{i<j}a_iQ/P_i=1−Q`),
[TOP_FLOOR.md](../../wave3/teamB_localization/TOP_FLOOR.md) (flow
`Σ_nonroot wv=xa`, `P`-range),
[FULL_ORDER.md](../../wave3/teamB_localization/FULL_ORDER.md) (ordering,
`g=1−Y_m/x<3/20`, `U_m=1−P_{m−1}Y_m=c_{m−1}`),
[LAST-SPLIT.md](../../../continuous/rate/LAST-SPLIT.md) §2 (extended
coefficient recursion and slope bounds),
[TRUE-RADIAL.md](../../../continuous/rate/TRUE-RADIAL.md) §1–§2 (tree,
`E(v)`, weights, coordinates),
[TERMINAL_GLOBAL.md](../../wave3/teamB_localization/TERMINAL_GLOBAL.md)
(raw recursion `L_v(n_v−K) = −d+Σ g_vi n_child`, weight rule),
[DIAGONAL_TELESCOPING.md](../../prover/DIAGONAL_TELESCOPING.md) (13)–(14)
(raw monotonicity, inductive slope bound).

**General model, re-derived from these originals** (used throughout; each
identity is checked exactly in `verify_uniform_bounds.py`):

- Masses `f_i` sum to 1 with `f_0=q` at cost 0. Hazards
  `a_i := f_i/F_i`, `P_i := q/F_i = Π_{l≤i}(1−a_l)`, `F_i=q/P_i`
  (reparameterization; makes `f_i = qa_i/P_i` and
  `Σ_{l≤i}a_l/P_l = 1/P_i−1` hold identically).
- FIRST_GLOBAL's root gain `a_iy_i` equals TERMINAL_GLOBAL's root edge
  numerator `f_i(1−c_i)/(qx)`, which gives **`c_i = 1−xP_iy_i`** — each
  cost is fixed by its own rank's profit. (Diagonal check:
  `c_i=1−P_ix`, `y_i=1` ✓; FULL_ORDER's `U_m=1−P_{m−1}Y_m=c_{m−1}` is
  then exact, the equality holding by the terminal tie `Y_{m−1}=Y_m`.)
- Child rule (universal, from the buyer cutoff):
  `v' = c_i − (a_i/(1−a_i))(u−c_i)`, price coefficient
  **`h_{v'} = P_{i−1}y_i − (a_i/(1−a_i))h_u`** where `v=1−xh_v`.
  Root's rank-`i` child: `h = P_{i−1}y_i`, cutoff `1−xP_{i−1}y_i`.
- Denominator: `E(v)/(qx) = r + b_v` with
  **`b_v = 1−h_v + Σ_l a_l(y_l−h_v/P_l)₊`** (from
  `E(v)=Σ_l f_l(v−c_l)₊` and `f_l(v−c_l) = qxa_l(y_l−h_v/P_l)`).
- Weight rule `w' = w·g/(r+b_{v'})` with gain `g = a_i(y_i−h_u/P_i)₊`
  (from `w' = w f_i(u−c_i)/E(v')`).
- Raw recursion at every selected positive node (TERMINAL_GLOBAL
  unfolding convention), normalized by `K`:
  **`L·ν = L − d + Σ g·ν_child`**, `ν = n/K`, `d = δ/K`, `L = E/(qx)`.
- A node with incoming rank `i` has value `v ∈ [c_{i−1}, c_i)`:
  `v' ≥ c_{i−1} ⟺ P_{i−1}(y_i−y_{i−1}) ≤ (a_i/(1−a_i))h_u`, true by
  ordering `y_i ≤ y_{i−1}`. Hence **every node with incoming rank `> j`
  has value `≥ c_j`** — this grounds ORDER_SPLIT line 27 ("common parent
  `v≥c_j`") and `l = (v−c_j)/(xP_j) ≥ 0` at all nonroot parents.

## 2. Notation mapping

ORDER_SPLIT `N=(1−d/V)₊`, `p=(1−fN)/V` relate to ORDER_ROWS
`N_OR=K−δ/D_OR`, `p_OR=(K−QN_OR)/D_OR` with `D_OR = U−by = V` (proved in
§4): `N = N_OR/K` (when positive), and `p ≥ p_OR/K` because
`f = 1−P ≤ Q` and `N ≥ 0`. ORDER_SPLIT's `p` is a deliberate weakening.

## 3. Bound A: `n_j/K ≤ nmax` — proof

Claim (lines 65, 77–78): `nmax = 1+(P²/2+Ph−d)/V` and the root score
satisfies `n_j/K ≤ nmax` "by LAST-SPLIT §2 on the prefix with hypothetical
next coordinate h".

1. **The root's rank-`j` child sits exactly at LAST-SPLIT §2's extended
   coefficient `ν_{j−1}(h)`.** Its price coefficient is `h_v = Qy`
   (`Q=P_{j−1}`). Its `b_v`:
   ranks `l<j` contribute `a_l(1−Qy/P_l) > 0` (since `Qy/P_l ≤ y < 1`);
   rank `j` contributes `b(y−Qy/P_j) = by(1−1/(1−b)) < 0 → 0`; ranks
   `l>j` contribute 0 (since `y_l ≤ y < Qy/P_l`, as `P_l < P_j`).
   Hence `b_v = 1−Qy + P − Qy(1/Q−1) = P + (1−y) = P+h`, so the
   denominator is `r+P+h = V` **exactly**.
2. **Its live children are exactly ranks `l<j`**, with gains
   `g_l = a_l(1−Qy/P_l) = a_l[1−(Q/P_l)(1−h)]` — LAST-SPLIT §2's `g_l`
   at prefix `i=j−1`, argument `t=h` — and child arguments
   `s_l = a_l−g_l` matching §2 (the child rule
   `h' = P_{l−1}−(a_l/(1−a_l))h_u` is §2's `h = P_{l−1}(1−s_l)`).
   Ranks `≥ j` have zero gain at this node and at every deeper node
   (larger `h` only decreases `y_l−h/P_l`), and all ranks `l<j` have
   `y_l=1`: **the whole subtree below is exactly the diagonal prefix
   family**, i.e. §2's recursion with deficit `d` throughout.
3. **§2 induction, re-derived** (upper bound needs no activation):
   `Qν_i = Q−d+Σ_{l≤i}g_lν_{l−1}(s_l) ≤ Q−d+Σg_l(1+p_{l−1})` by
   induction (`ν_{l−1} ≤ 1+p_{l−1}`; base `ν_0 = 1−d/Q`), and the
   telescoping identity `Σ_{l≤i}g_l(1+p_{l−1}) = p_it+Σ_{l≤i}a_lp_{l−1}`
   (from `Σh_l(1+p_{l−1}) = p_i` with `h_l = a_lP_i/P_l`, verified
   exactly in the check script). With `i=j−1`, `t=h`, `Q=V`:
   `V·(n_j/K) ≤ V−d+Ph+Σ_{l<j}a_lp_{l−1}`.
4. `Σ_{l<j}a_lp_{l−1} = (P²−Σ_{l<j}a_l²)/2 ≤ P²/2`. Therefore
   `n_j/K ≤ 1+(P²/2+Ph−d)/V = nmax`. ∎

Monotonicity used by the coarse tests (line 83): `∂nmax/∂h =
[PD−P²/2+d]/(D+h)²` and `PD−P²/2 = Pr+P²/2 > 0`, so `nmax` is increasing
in `h` ("increasing since PD≥P²/2" ✓) and decreasing in `d`
(`∂nmax/∂d = −1/V < 0`).

**Lower bound `N ≤ n_j/K` at any parent `v ≥ c_j`** (used by the nonroot
bracket, §7): the rank-`j` child at parent `v` has price coefficient
`h_c = Q(y−αb)` and denominator `L_j(v) = U−b·l` — proved exactly:
`b_c = 1+P−h_c/Q` (ranks `>j` are never live at a rank-`j` child, since
`y_l(1−b)Π_{j<l'≤l}(1−a_{l'}) < y(1−b) ≤ y−αb`; rank `j` contributes
`−bl/(1−b) ≤ 0`), and `U−bl = V+bα ≥ V`. The recursion plus grandchild
positivity (prefix-diagonal subtree; §2's lower bound `0≤ν_i` needs
`d ≤ r`, which holds by FIRST_GLOBAL's `δ<Kr`) gives
`n_j/K ≥ 1−d/L_j(v) ≥ 1−d/V`, and `> 0` when the positive part binds
(since `L_j(v) ≥ V > r > d`). ∎

## 4. Bound B: `W ≤ w` — proof

Claim (lines 64, 81): `W ≤ w = [H−u/r−log(1+(P−u)/R)−b₀y/V]₊` "by root
rectangles". `W` sums the weights of the nonroot parents, which are
exactly the nodes with incoming rank `> j` (ORDER_ROWS); `H` sums all
nonroot weights. So `H−W` is the weight of nonroots with incoming rank
`≤ j`, which includes at least the root's rank-`1…j` children:

- **Rank-1 child**: `h = P_0y_1 = 1`, `b_v = 1−1+Σ_l a_l(y_l−1/P_l)₊ = 0`
  (all terms `≤ 0` since `y_l ≤ 1 ≤ 1/P_l`), so the denominator is `r`
  **exactly** and the weight is `u/r` **exactly** (gain `a_1y_1 = u`).
  This also re-derives FIRST_GLOBAL's "the first cutoff is `s=1−x`".
- **Rank-`i` children, `2≤i≤j−1`** (plateau, `y_i=1`): `h = P_{i−1}` and
  `b_v = 1−P_{i−1}+Σ_{l<i}a_l(1−P_{i−1}/P_l) = p_{i−1}` **exactly**
  (ranks `≥ j` contribute 0 since `y_l ≤ 1 < P_{i−1}/P_l`). So the
  weight is `a_i/(r+p_{i−1})`, and left rectangles give
  `Σ_{i=2}^{j−1} a_i/(r+p_{i−1}) ≥ ∫_u^P dz/(r+z) = log(1+(P−u)/R)`
  with `R = r+u`.
- **Rank-`j` child**: gain `by`, denominator `V` (§3.1), weight
  `by/V ≥ b₀y/V` for any lower bound `b₀ ≤ b`.

Therefore `W ≤ H−u/r−log(1+(P−u)/R)−b₀y/V`, and the positive part is
free since `W ≥ 0`. ∎

Also proved exactly (used by Bound C and the C++): **`U = E(c_j)/(qx) =
r+1+P−(1−b)y = V+by`** (evaluate `b_v` at `h(c_j) = P_jy`: ranks `>j`
contribute 0, rank `j` contributes 0), and **the denominator at any
nonroot parent `v` is `U + l + Σ_{l>j}g_l(v)`** (algebra with
`h_v = P_j(y−l)`; both checked exactly in the script). This is the
ORDER_ROWS flow decomposition; the flow cancellation `e = t−UW` itself is
cited (ORDER_ROWS lines 44–47; numerically verified by
`verify_order_rows.py` over all tie patterns).

## 5. Bound C: `e ≤ m` — proof

Claim (line 51): `e ≤ m = min(A−rH, T−U₀log(1+T/(U₀+ε)))` with
`T = A−P−b₀`, `U₀ = D+b₀`, justification at lines 53–58.

1. **Flow inputs.** `e = t−UW` (ORDER_ROWS) with `t = Σ_{i>j}a_iy_i`.
   `t ≤ Σ_{i>j}a_i = A−P−b ≤ A−P−b₀ = T` (since `y_i ≤ 1`, `b ≥ b₀`).
   `U = V+by ≥ D+b₀ = U₀` ⟺ `h+by ≥ b₀` ⟺ `b+h(1−b) ≥ b₀` ✓ (`b ≥ b₀`,
   `h ≥ 0`, `b<1`).
2. **Rectangle lower bound on `W`.** ORDER_ROWS gives
   `W ≥ log(1+t/(U+y−y_m))`; since `y−y_m ≤ 1−y_m = g* < ε` (FULL_ORDER
   §1: `g < 3/20 = ε`; `y ≤ 1`), `W ≥ log(1+t/(U+ε))`.
3. **Monotonicity of `φ(t,U) = t−U·log(1+t/(U+ε))`** (the line 55–56
   hint "differentiate or integrate `1−U₀/(U₀+ε+z)`"):
   `∂φ/∂t = 1−U/(U+ε+t) ≥ 0`;
   `∂φ/∂U = −log(1+s)+Us/((U+ε)(1+s)) ≤ 0` with `s = t/(U+ε)`, using
   `log(1+s) ≥ s/(1+s)` and `U/(U+ε) ≤ 1`. Hence
   `e = t−UW ≤ φ(t,U) ≤ φ(T,U) ≤ φ(T,U₀) = T−U₀log(1+T/(U₀+ε))`. ∎
   (If `T < 0` then `t ≤ T < 0` is impossible since `t ≥ 0`: such boxes
   contain no first-drop configuration; the code's positive-part `T`
   keeps this excluded, line 57–58.)
4. **Second component `e ≤ A−rH`.** Pointwise
   `l = (v−c_j)/(xP_j) ≤ (v−s)/x = 1−h_v` ⟺ `−(1−v)(1−P_j) ≤ xP_jh`,
   whose left side is `≤ 0` and right side `≥ 0`. Hence
   `e = Σ_suffix w·l ≤ Σ_suffix w(1−h_v) ≤ Σ_all nonroot w(1−h_v)`
   (terms `≥ 0` since `h_v ≤ 1`) `= a−rH` (flow `Σwv = xa`, TOP_FLOOR;
   `r+1−h_v = v/x`) `≤ A−rH` (`a ≤ A`). ∎

The code uses `gap` (a refined upper bound on `g*`, ORDER_SPLIT lines
102–116, outside the reviewed range) in place of `ε`: valid and tighter,
since `y−y_m ≤ g* ≤ gap` and a smaller denominator offset only enlarges
the `W` lower bound.

## 6. Ties

- **Prefix plateau ties** (`Y_l = x`, `l<j`): definitional to "first drop
  at `j`"; every step above uses only `y_l = 1` for `l<j`. ✓
- **Suffix ties** (`Y_j = Y_{j+1} = …`): at `v = c_j` exactly,
  `α = (1−c_j)/(xP_j) = y` so `l = 0`; at all other nonroot parents
  `v > c_j` so `l > 0`. Zero-gain ranks stay zero-gain throughout the
  derivations (all zero-gain arguments above are strict inequalities that
  only weaken under ties). ✓
- **`h → 0`** (drop vanishes): Bound A holds at `t=0`
  (`ν ≤ 1+(P²/2−d)/D`); the setting excludes it (`0<h`) but no step
  divides by `h`. ✓
- **`b₀ = 0`**: `T = A−P`, `U₀ = D`, and `w` subtracts nothing for the
  `j`-cell; all steps valid. ✓
- **Terminal tie** `Y_{m−1}=Y_m`: used only for FULL_ORDER's
  `U_m = c_{m−1}`, not inside the four bounds. ✓
- **`l = 0` parents** (incoming rank `j+1` at `v=c_j`): the bracket bound
  steps that multiply by `l` simply vanish; `e = Σwl` keeps those terms
  at 0; the flow `e = t−UW` is exact regardless. ✓

## 7. Bound D (nonroot bracket) and the chains to (2), (3) — proof

Claim (lines 79–82): at a nonroot parent `v`, bracket/`K` `
≤ y−QαN+bpl`, using `n_i≤n_j≤n(v)`, nonnegative lower slopes, `α≤1`.

With ORDER_ROWS (1)'s bracket `y·d_v + l(n_j+bαp_j) + αB_v`,
`d_v = K−n(v)`:

`bracket/K = y − y·n(v)/K + l·n_j/K + bαl·p_j/K + αB_v/K`.

1. `n(v) ≥ n_j` (coordinate ordering + nonnegative slopes; cited
   HAZARD_ROWS line 40 / FULL_ORDER §2 / DIAGONAL_TELESCOPING (13)):
   `−y·n(v)/K + l·n_j/K ≤ (l−y)·n_j/K = −α·n_j/K` (exact, `l = y−α`).
2. `B_v ≤ (1−Q)n_j` (ORDER_ROWS; needs `n_i ≤ n_j`, `g_ip_i ≥ 0`
   "nonnegative lower slopes", and `Σ_{i<j}a_iQ/P_i = 1−Q` — telescoping,
   verified exactly): `αB_v/K ≤ α(1−Q)n_j/K`. Running total:
   `y − αQ·n_j/K + bαl·p_j/K`.
3. `n_j/K ≥ N` (§3 lower bound, any parent `v ≥ c_j`), `α,Q ≥ 0`:
   `−αQ·n_j/K ≤ −QαN`.
4. `p_j/K ≤ p` (ORDER_ROWS "by (14)"; DIAGONAL_TELESCOPING (14) plus
   segment concavity — cited), `α ≤ 1` (`α ≤ (1−c_j)/(xP_j) = y ≤ 1`
   since `v ≥ c_j` — proved in §1), `l ≥ 0` (`l = (v−c_j)/(xP_j)`, `v ≥ c_j`
   — proved in §1): `bαl·p_j/K ≤ bpl`. ∎

**Summation and chain to (3)** (lines 81–86). `Σwα = yW−e`
(definitional, `l = y−α`), so the nonroot sum is
`≤ yW − QN(yW−e) + bp·e`. Then, with `ζ(z) := z−fN(z−m)₊`:

- `yW−QN(yW−e) = yW−fN(yW−e) + (f−Q)N(yW−e) ≤ yW−fN(yW−e)`, since
  `f = 1−P ≤ Q` and `yW−e = Σwα ≥ 0`;
- `yW−fN(yW−e) ≤ ζ(yW)`: if `yW ≥ m` use `e ≤ m`; if `e ≤ yW < m` the
  left side is `≤ yW = ζ(yW)`; and `yW ≥ e` always holds because
  `e = Σwl ≤ yΣw = yW` (`l ≤ y ⟺ α ≥ 0 ⟺ v ≤ 1`);
- `ζ` is nondecreasing (slope `1` below `m`, `1−fN ≥ 0` above), so
  `ζ(yW) ≤ ζ(yw)` by Bound B (`W ≤ w`, `y ≥ 0`);
- `bp·e ≤ bp·m ≤ (A−P)·p·m` (`e ≤ m`, `b ≤ A−P`, `p ≥ 0`).

The root bracket is `y·n_j` (`α=0`, `d_v=0` at the root), so
root/`K` `≤ y·nmax` by Bound A. Replacing `b` by `b₀` on the left of (3)
only shrinks it (`C(1+H) > 0`). This is exactly (3):
`[C(1+H)/(1−b₀)−yH]/K ≤ y·nmax + yw − fN(yw−m)₊ + (A−P)pm`. ∎

**Chain to (2)** (lines 67–71) was reconstructed and checked by
positivity-bridge §2 step 3; the two dropped terms are nonnegative by
`l ≤ y` (so `e ≤ yW`) and `h,N,W ≥ 0` — both re-verified here
(§6, §7). The remaining steps (`b→b₀`, `e≤m`, `1+by ≤ 1+A−P`, divide by
`K` with `C/K = d+(1+r+a)/K`) are monotone weakenings in the safe
direction.

## 8. Exact gaps — cited original facts not re-derived here

No unsupported inference was found in lines 49–85. The following inputs
are cited to their original files and were not independently re-proved
in this review (each is checkable against its source):

1. ORDER_ROWS flow `e = t−UW` and root-rectangle `W ≥ log(1+t/(U+y−y_m))`
   (ORDER_ROWS.md lines 44–47). The denominator decomposition
   `U+l+Σ_{l>j}g_l` was re-derived exactly (§4); the rectangle
   integration step itself (weight per unit gain `≥ 1/(U+y−y_m+z)` over
   the suffix gain range) is cited.
2. `n_i ≤ n_j ≤ n(v)`, nonnegative lower slopes, `p_j ≤ p` "by (14)"
   (HAZARD_ROWS.md line 40, ORDER_ROWS.md line 42,
   DIAGONAL_TELESCOPING.md (13)–(14), FULL_ORDER.md §2).
3. `δ < Kr`, `δ ≥ A²/2`, `Σ_nonroot wv = xa`, `KG = C+δH`
   (FIRST_GLOBAL.md, TOP_FLOOR.md).
4. FULL_ORDER §1 (`g < 3/20`) and the `P`-range (TOP_FLOOR) are
   computer-verified chamber premises; per drop-110 README §5 they are
   certified count-free at cap `91/20`, and `K_bin < 91/20` exactly.
5. Outside lines 49–85 but used by the C++: the children subtraction
   (ORDER_SPLIT lines 127–137, in `bw`), the `gap` refinement (lines
   102–116), and the refined tests (lines 139–158, incl. the `W`-interval
   endpoint split at lines 143–147). Their directions were spot-checked
   (§9); their analytic content was not re-derived here.

## 9. Verification of each use in the drop-110 C++

Source: [../drop-110/verify_order_split_drop_110.cpp](../drop-110/verify_order_split_drop_110.cpp)
(SHA-256 `c50862312c8a77d5bb141b3dc1083e92481b4d061b0817a523231a72b3df3bb2`).
Every rejection predicate has the form `(LHS_lower − RHS_upper).l > 0`;
soundness requires each bound to enter in the direction listed. All
checks below were done against the pinned source; the script
`verify_uniform_bounds.py` re-checks the syntactic inventory.

| Bound variable | C++ site | Use | Direction check |
| --- | --- | --- | --- |
| `nmax` | `n0=1+(sq(P)/2+P*gap−dn)/(D+gap)` (coarse, pred. line 192) | subtracted in `E` | `n0.h ≥ nmax(h_true)`: `nmax` increasing in `h` (§3), `gap.h ≥ h`, outward interval ops; `dn` lower-bounds `d` and `nmax` decreases in `d` ✓ |
| `nmax` | `nmax=1+(sq(P)/2+P*h−dn)/V` in `decline(h)` (preds. 202, 222, 238) | subtracted as `−y*nmax` | `h` interval contains `h_true`, `V=D+h` contains `V_true`, `dn ≤ d` ⟹ `nmax.h ≥ nmax_true` ✓ |
| `w` | coarse `w=pos(H−u/r−logR(pos(P−u),R)−b*(1−gap)/(D+gap))` (pred. 192) | subtracted | code subtracts `≤ b₀y/V` (`b.l ≤ b₀`, `1−gap.h ≤ y`, `D.h+gap.h ≥ V`), so `w.h ≥ w_true ≥ y·w_true` (`y≤1`) ✓ |
| `w` | refined `bw=pos(H−children−u/r−logR(...)−b*y/V)` in `decline` (preds. 202, 222) | subtracted as `−y*bw` | same direction; `children` subtraction is item 5 of §8 (out of range) |
| `m` | `m=min(pos(A−r*H).h,(T.h−U.l*logR(T.h,U.l+gap)).h)` (preds. 177, 192, 201, 202) | RHS upper | `m.h ≥ φ_gap(T.h,U.l) ≥ φ_gap(T_true,U₀,true) ≥ e` (`T.h ≥ T`, `U.l ≤ U₀`, `φ` monotone §5; `gap ≤ ε` only tightens) ✓; `pos(A−rH)` binds only on boxes with no actual configuration (§5.4) |
| `m` | `M=min(m.h,(T1.h−U1.l*logR(T1.h,U1.l+pos(gap−h).h)).h)` in `hazard(B)` (preds. 220, 222, 229, 234, 238) | RHS upper | same, with remaining decline `gap−h` (ORDER_SPLIT line 138) ✓ |
| `N` | `n=pos(1−du/V)` (coarse `N=pos(1−du/D)`) | `+h*n` in (2) LHS; `−f*n*pos(…)` in (3) RHS | `du ≥ d` and `V ∋ V_true` (coarse `D ≤ V`) give `n ≤ N`: lower bound, correct for both the added LHS term and the subtracted RHS term ✓ |
| `p` | `sl=(1−f*n)/V` (coarse `slope=(1−f*pos(1−du/D))/D`) | subtracted as `−y*sl`, `−sl*(…)*m` | `sl.h = (1−f.l·n.l)/V.l ≥ (1−fN)/V = p` ✓ upper bound, correct for subtracted terms |
| nonroot bracket | not coded separately; enters via the summed (3) predicates (192, 202, 222, 238) | RHS upper | the `yw − fN(yw−m)₊` pair is kept grouped as `ζ(yw)` in the code (`−y*bw + f*n*pos(y*bw−m)`), and `ζ` increasing (§7) makes the coarse `y→1` replacement safe ✓ |
| (2) predicates | lines 177 (coarse), 201 (`decline`), 220 (`hazard`, restores `+f*n*alpha` with `alpha=pos(y*W−M) ≤ (yW−e)₊`) | LHS lower − RHS upper | `zz.l ≤ C(1+H)/K` (`c ≤ C`, `k ≥ K`, `dn ≤ d`, `al ≤ a`); `Z/(1−b).l = Z.l/(1−b.l)` implements the `b₀` weakening ✓ |

The cap `k = 4071/1000` enters only as an upper bound on `K`; all 23 cap
uses are upper-bound uses with verified positivity side conditions
(drop-110 README §3), including the grouped-numerator substitution in
(3) (`ch(1+H)/(1−b)−yH ≥ 1 > 0`, cap-independent).

## 10. Applicability at every finite `k ≥ 110`

- The four bounds are algebraic in the tree quantities
  `(a_i, y_i, r, x, K, δ)`; `K` enters only through `d = δ/K` and through
  cap substitutions that are upper-bound uses. **No step uses the hazard
  count `m = k−1`**, the number of ranks, or any `k`-specific constant.
- The chamber premises they rely on — ordering and `g < 3/20`
  (FULL_ORDER), the `P`-range (TOP_FLOOR), `δ < Kr`, `δ ≥ A²/2`, the flow
  identities (FIRST_GLOBAL) — are stated for attaining sellers at
  `k ≥ 8` and are certified count-free at cap `91/20`
  (drop-110 README §5); `K_bin < 91/20` exactly, so they apply at every
  `k ≥ 110`.
- The odds cap `κ_k < 4071/1000 ≤` binary64 cap holds for **every**
  `k ≥ 110` by the exact rational chain of drop-110 README §4 (30
  contiguous activation windows tiling `[110,∞)`, max window cap
  `== 4071/1000` exactly, all chord witnesses replayed).
- The cover arithmetic is count-free and sound at any `m ≥ 1`, mirrored
  exactly at `m = 109` (drop-110 README §6); the first-drop setting retains
  `m = k−1 ≥ 109 ≥ 2` positive ranks, so both exponential floors exist
  (§5).
- Conclusion: the four bounds and their C++ uses are valid simultaneously
  for all finite `k ≥ 110`, conditional on the inherited theorems listed
  in drop-110 README §8 (which this review did not re-prove).

## 11. Short checks

```sh
python3 -B verify_uniform_bounds.py
```

Stdlib only, exact rational arithmetic (`Fraction`), no floats in logic
checks. The script verifies:

1. **General-model identities** on seeded rational families: `c_i =
   1−xP_iy_i` consistency (`f_i(1−c_i) = qxa_iy_i`), the child rule
   `h' = P_{i−1}y_i − (a_i/(1−a_i))h_u`, `E(v)/(qx) = r+b_v` computed
   directly from `E(v) = Σf_l(v−c_l)₊`, and the weight rule.
2. **Bound A algebra**: the telescoping identities
   `Σh_l(1+p_{l−1}) = p_i`, `Σg_l(1+p_{l−1}) = p_it+Σa_lp_{l−1}`;
   `Σ_{l≤i}a_lp_{l−1} ≤ p_i²/2`; the root rank-`j` child denominator
   `b_v = P+h`; the plateau children `b_v = p_{i−1}`; rank-1 child
   `b_v = 0`; `U = r+1+P−(1−b)y = V+by`; `L_j(v) = U−bl`; the parent
   denominator decomposition `U+l+Σ_{l>j}g_l`; `nmax` increasing in `h`.
3. **Bound B algebra**: the left-rectangle inequality
   `Σ_{i=2}^{j−1}a_i/(r+p_{i−1}) ≥ log(1+(P−u)/R)` on rational grids
   (log compared via exact series bounds).
4. **Bound C algebra**: `φ` monotonicity signs on grids;
   `log(1+s) ≥ s/(1+s)`; `l ≤ 1−h_v` pointwise; `t ≤ T`, `U ≥ U₀`.
5. **Bound D algebra**: `Σ_{i<j}a_iQ/P_i = 1−Q`; `α ≤ y`, `l ≥ 0` at
   `v ≥ c_j`; `ζ` nondecreasing; the chain
   `yW−QN(yW−e) ≤ ζ(yW) ≤ ζ(yw)` on seeded configurations with
   `f ≤ Q`, `e ≤ min(m, yW)`, `W ≤ w`.
6. **C++ inventory**: parses the pinned drop-110 source and confirms the
   bound variables (`n0`/`nmax`, `w`/`bw`, `m`/`M`, `N`/`n`, `p`/`sl`)
   appear in the predicted predicates with the predicted signs, and that
   every ORDER_SPLIT-derived rejection tests `(LHS−RHS).l > 0`.
