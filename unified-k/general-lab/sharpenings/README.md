# Sharpenings review: ORDER_SPLIT.md lines 102–158 as used by drop-uniform

**Update.** The endpoint argument in [the resolution of OB-1](OBJECTIONS.md#resolution-of-ob-1) closes the maxsum direction under the stated moment and interval hypotheses.

**Question (from thread 7e60c247, item left open by
[../uniform-bounds/README.md](../uniform-bounds/README.md) §8 item 5 and
[../original-split/OBJECTIONS.md](../original-split/OBJECTIONS.md) O5).**
Independently re-derive the ORDER_SPLIT lines 102–158 sharpenings — the
`gap` tail-test loop, the root-rectangle refinements, the children
subtraction, the `m`/`W`-interval refinements of (2)–(3), and the
equation-(1) refinements — as used by
[../drop-uniform/verify_order_split_drop_uniform.cpp](../drop-uniform/verify_order_split_drop_uniform.cpp),
and check every C++ direction. This note covers exactly lines 102–158;
lines 49–85 were reviewed in ../uniform-bounds, and lines 3–101 (setting,
the base equation (1), the gain corrections) are outside both reviews.

**Verdict.** All five sharpening blocks are re-derived below from the
original definitions, with every step either proved here or cited to a
specific original fact listed exactly in §8. Every use in the drop-uniform
C++ was direction-checked; all rejection predicates have the form
`(LHS_lower − RHS_upper).l > 0` and each bound enters in the sound
direction, with one exception recorded as an open proof obligation:
the `maxsum` W-interval test (cpp lines 234–237) is verified
mechanically over ~1.4×10⁵ exact free-atom samples under precisely the
verified interval facts (zero violations) but its analytic direction
proof is incomplete — see [OBJECTIONS.md](OBJECTIONS.md) OB-1. The
companion ζ-grouped tests (cpp lines 191, 201, 221) are proved sound
analytically in §6.4.

| Block | ORDER_SPLIT lines | C++ site(s) | Status |
| --- | --- | --- | --- |
| S1 gap/tail test | 102–116 | prefix gap loop; line 206 | Proved (§3), directions checked (§7) |
| S2 root rectangles | 118–125 | lines 184–186 | Proved (§4), directions checked (§7) |
| S3 children subtraction | 127–137 | lines 192, 195, 214–217 | Proved (§5), directions checked (§7) |
| S4 m/W refinements | 138–147 | lines 212–213, 218–221, 234–237 | Proved (§6); ζ-tests proved, `maxsum` mechanical (§6.4, OB-1) |
| S5 equation-(1) refinements | 149–158 | lines 228, 233 | Proved (§6.5), directions checked (§7) |

---

## 1. Setting and model

Setting (ORDER_SPLIT lines 3–8): FULL_ORDER, first drop at `j`
(`Y_1=…=Y_{j−1}=x > Y_j ≥ … ≥ Y_m`), `P=Σ_{i<j}a_i`, `D=r+P`, `b=a_j`,
`y=Y_j/x=1−h`, `V=D+h`, `U=V+by`, `d=δ/K`, `f=1−P ≤ Q=P_{j−1}`,
`0<h≤ε=.15`, `.03(1+r)<P<.17(1+r)`, `P<1`. Write `g*=1−Y_m/x` for the
actual final decline; `gap` is any valid upper bound on `g*` (starts at
`.15` by FULL_ORDER §1, then decreases).

Model (re-derived in ../uniform-bounds §1 and re-verified exactly here,
check A1): masses `f_i=qa_i/P_i`, `f_0=q`; costs `c_i=1−xP_iy_i`;
`E(v)/(qx)=r+b_v` with `b_v=1−h_v+Σ_l a_l(y_l−h_v/P_l)₊`,
`h_v=(1−v)/x`; child rule `h'=P_{i−1}y_i−(a_i/(1−a_i))h_u`; weight rule
`w'=w·g/(r+b_{v'})` with `g=a_i(y_i−h_u/P_i)₊`; raw recursion
`L·ν=L−d+Σg·ν_child` (`ν=n/K`, `L=E/(qx)`), giving `ν ≥ 1−d/L` at every
selected positive node (children scores ≥ 0; needs `d≤r`, i.e.
FIRST_GLOBAL's `δ<Kr`).

Exact denominator identities proved here (check A1), used throughout:

- Root rank-1 child: denominator `r` exactly, weight `u/r` exactly.
- Root plateau child `i` (`2≤i≤j−1`): denominator `r+p_{i−1}` exactly.
- Root rank-`j` child: `b_v=P+h`, denominator `V=D+h` exactly.
- Root suffix child `i>j`: denominator `r+1−y_i+z_i` exactly, where
  `z_i=Σ_{l<i}a_ly_l` is the cumulative normalized gain.
- First-drop `U_j=1−Q Y_j`: `E(U_j)/(qx)=V` exactly.
- Last-strict-split `U=1−P_{j'−1}Y_m`: `E(U)/(qx)=r+p_last+g*` exactly
  (`p_last` = prefix gain at the last split), because prefix ranks
  contribute `p_last−(1−g*)(1−Q)` and suffix ranks contribute 0.
- Rank-`i` child (`i<j`, plateau) of a nonroot parent with coefficient
  `h_v ≤ P_jy_j < P_i`: `b_{v'}=p_{i−1}+ρ_ih_v/P_{i−1} ≤ p_i`, so the
  child denominator is `≤ r+p_i`.
- Rank-`j` child of a nonroot parent at `l=(v−c_j)/(xP_j)`: denominator
  `U−bl` exactly.

## 2. Notation for the C++

`k` = cap (upper bound on `K`); `c,cc` lower bounds on `C`; `dn,dl` lower
bounds on `d`/`d₀`; `du` upper bound on `d` (point interval);
`amin` lower bound on `a`; `n=pos(1−du/V)`, `N=pos(1−du/D)` lower bounds
on `N=(1−d/V)₊`; `sl=(1−f·n)/V`, `slope` upper bounds on `p`; `m,M`
upper bounds on `e`; `W` lower bound on `W`; `Wplus,bw,w` upper bounds on
`W`; `B` the `b`-subdivision interval (`B ∋ b` at feasible leaves;
the outer `b` is a point lower bound on `b` from the (1)-loop).

## 3. S1 — the gap/tail test (lines 102–116)

**Claim.** With `D=r+P`, any positive `B ≤ (H+C/A)/K`, and any `d⁺ ≥ d`:

    1−D·B−(1−P)(1−d⁺/D)  ≥  g*·[B + d⁺(1+r)/(D(D+g*))].        (S1)

**Derivation.** TAIL_MOTION (1) at the last strict split, divided by
`xK` (`x=Y_1`), reads — note the RHS `K·x_TM/(xK)=y_m=1−g*`, which
produces the leading `+g*` term:

    g* + (r+p_last+g*)(H+n̄)/K + (1−p_last−g*)(n₀/K) ≤ 1.        (†)

Decreasing the prefix `p_last → P` weakens the left side because
`∂/∂p = (H+n̄−n₀)/K ≥ 0` (TAIL_MOTION: `n̄≥n₀`; `H≥0`): with `D=r+P`,

    g* + (D+g*)(H+n̄)/K + (1−P−g*)(n₀/K) ≤ 1.

Substitute the lower bounds `(H+n̄)/K ≥ (H+C/a)/K ≥ (H+C/A)/K ≥ B`
(coefficient `D+g* > 0`; `n̄ ≥ C/a` cited from FULL_ORDER §1) and
`n₀/K ≥ 1−d/(r+p_last+g*) ≥ 1−d⁺/(D+g*)` (exact denominator
`r+p_last+g* ≥ D+g*` by §1; raw-recursion bound; coefficient
`1−P−g* ≥ 0` by the initial ranges `P<.17(1+r)`, `g*≤.15`, `r<4`):

    (S)   g* + (D+g*)B + (1−P−g*)(1−d⁺/(D+g*)) ≤ 1.

`(S)` is *exactly equivalent* to (S1): both clear (multiply by
`D(D+g*)>0`, divide by `D>0`) to the same quadratic

    B·g*² + (2BD+d⁺−P)·g* + (D²B−PD−(1−P)d⁺) ≤ 0,

using the identity `(1−P)/D − g*(1+r)/(D(D+g*)) = (1−P−g*)/(D+g*)`
(which holds because `P+r=D`). Checked exactly on rational grids
(check A2). ∎

**Code (prefix lambda).** `B=(H+c/A)/k`; `rem=1−D*B−(1−P)*(1−du/D)`;
`m=B+du*(1+r)/D/(D+gap)`; `gap=min(gap.h,(rem/m).h)`, 4 iterations;
`rem.h<0 → gap=−1 → reject`. Directions (§7): `B.l ≤ (H+C/A)/K`;
`rem.h ≥ rem_true`; `m.l ≤ m_true(ḡ)`; `m` strictly decreasing in `g`
(`m'=−d⁺(1+r)/(D(D+g)²)<0`), so `rem/m(ḡ) ≥ rem/m(g*) ≥ g*` whenever
`ḡ ≥ g*` and `rem_true ≥ g*·m(g*) > 0`; `rem.h<0` implies
`rem_true<0`, contradicting `rem_true ≥ g*·m(g*) ≥ 0` — infeasible,
reject sound. The initial `gap=.15 ≥ g*` is FULL_ORDER §1 (cited).
`amin=max(al.l,((1−gap)*A+gap*P).l)` implements
`a ≥ P+(1−gap)(A−P) = (1−ḡ)A+ḡP`, valid for **any** upper bound
`ḡ ≥ g*` (suffix `y_i ≥ 1−g* ≥ 1−ḡ`); code `.l = (1−ḡ)A.l+ḡP.l ≤
(1−ḡ)A_t+ḡP_t ≤ a_t` ✓.

**First-drop analog (line 114–115; cpp line 206).** TAIL_MOTION (1) at
the first drop gives `h + V(H+n̄_j)/K + (1−P−h)(n₀,j/K) ≤ 1` with the
exact denominator `V` (§1). Substituting `(H+n̄_j)/K ≥ (H+C/A)/K` and
`n₀,j/K ≥ 1−d/V` yields the code test
`V*(H+cc/A)/k+(y−P)*n+h > 1 → reject`; every code `.l` endpoint lies
below the true left side (§7) ✓.

## 4. S2 — root rectangles (lines 118–125)

**Claim.** The root children's total weight is at least
`u/r + log(D/R) + [j-rectangle] + [suffix rectangles]`, with the
suffix integrated against denominator `D+gap+w`.

**Derivation.** Rank-1 child: weight `u/r` exactly (§1). Plateau ranks
`2..j−1`: left rectangles `Σ a_i/(r+p_{i−1}) ≥ ∫_u^P dz/(r+z) =
log(D/R)` (each term `≥ log(1+a_i/(r+p_{i−1}))` via `log(1+x)≤x`;
telescoping product exact). Suffix ranks `i>j`: denominator
`r+1−y_i+z_i ≤ D+gap+w_i` with `w_i=z_i−P` (since `1−y_i ≤ g* ≤ gap`),
so left rectangles give `Σ_{i>j} a_iy_i/(D+gap+w_i) ≥ ∫_{by}^{by+t}
dw/(D+gap+w)` where `t=Σ_{i>j}a_iy_i` (suffix gain beyond rank `j`).
Rank `j`: weight `by/V ≥ b(1−gap)/(D+gap)` (`y≥1−gap`, `V=D+h≤D+gap`).

**Code line 184 (R1, `b=0` stage).** `u/r+logR(pos(P−u),R)+
logR(pos(amin−P),D+gap) > H → reject`. The last term is
`∫_0^{amin−P} dw/(D+gap+w)`; since `amin−P ≤ a−P = by+t` and the
integrand is positive, this is `≤ ∫_{by}^{by+t}`… in fact R1 folds rank
`j`'s gain into the integral (denominator `D+gap ≥ V` at `w=0`), which
is valid because rank `j`'s denominator `V=D+h ≤ D+gap`. All `.l`
endpoints lie below the true root weight `≤ H_t ≤ H.h` (§7) ✓.

**Code line 185 (R2).** `u/r+logR(pos(P−u),R)+b*(1−gap)/(D+gap)+
logR(pos(amin−P−b),U+gap) > H → reject` with `U=D+b`. The last term
equals `∫_b^{amin−P} dw/(D+gap+w)` (substitute `w=b+w'`). The valid
suffix integral runs over `w ∈ [by, by+t]`; the code range satisfies
`b ≥ by` and `amin−P ≤ by+t` (since `amin ≤ a`), so the code range is a
**subset** of the valid range and the integrand is positive — this is
exactly the text's "one may skip the rest through position `b₀` …
even if the `j` rectangle ends before `b₀`" (lines 122–125). The
`j`-term `b(1−gap)/(D+gap) ≤ by/V` ✓ (check A3). All `.l` directions
below true ✓ (§7).

**Coarse `w` (line 186).** `w=pos(H−u/r−logR(pos(P−u),R)−b*(1−gap)/
(D+gap))` — Bound B with the `j`-term `b(1−gap)/(D+gap) ≤ by/V`; valid
upper bound on `W` ✓.

## 5. S3 — children subtraction (lines 127–137)

**Claim.** The prefix-rank children of nonroot parents have total weight
at least `u(a/R−H)₊ + (P−u)(a/D−H)₊`, and the rank-`j` children of
nonroot parents weigh at least `b·e/U`.

**Derivation.** Nonroot parents (incoming rank `>j`) have value
`≥ c_j`, hence `h_v ≤ P_jy_j < P_i` for every prefix rank `i<j`
(../uniform-bounds §1). Their prefix-rank children are nonroot nodes
with incoming rank `≤ j`, hence counted in `H−W` and disjoint from the
root's children.

*Per-rank bound.* For plateau rank `i<j`, the rank-`i` child of parent
`v` has denominator `≤ r+p_i` (§1) and gain
`g_i = a_iy_i·(v−c_i)₊/(1−c_i)` (exact identity, check A4). So its
weight is `≥ w·g_i/(r+p_i)`, and summing over parents:
`Σ w' ≥ (a_iy_i/(r+p_i))·Σ_parents w(v−c_i)₊/(1−c_i)`.
TOP_FLOOR's multiplier estimate at rank `i` (with `D_i=r+p_i`):
`(v−c_i)₊/(1−c_i) ≥ (v/x−D_i)₊` (needs `c_i/x ≤ D_i` ⟺ `P_iy_i ≥
1−p_i`, true on the plateau by Weierstrass; and `1−c_i ≤ x`), so
summing over **all** nonroots and using the flow `Σwv=xa`, `Σw=H`:
`Σ w(v−c_i)₊/(1−c_i) ≥ (a−D_iH)₊`. Hence each prefix rank
contributes `≥ (a_iy_i/(r+p_i))(a−D_iH)₊`. Rank 1:
`(u/R)(a−RH)₊ = u(a/R−H)₊` ✓. Ranks `2..j−1` summed: each term
`≥ a_i(a−DH)₊/D` (since `D_i≤D`, `r+p_i≤D`, and `a−D_iH ≥ a−DH`),
and `Σ_{i=2}^{j−1}a_i = P−u`, giving `(P−u)(a/D−H)₊` ✓ (check A4).

*Rank `j`.* The rank-`j` child of parent `v` has denominator `U−bl`
exactly (§1) and gain `bl`, so weight `wbl/(U−bl) ≥ wbl/U`; summed over
parents: `≥ b·e/U` with `e=Σwl` ✓.

*Lowering `e`.* `e = t−UW` (ORDER_ROWS flow, cited) `≥ t_low − U·w`
with `w` any upper bound on `W`, so `e ≥ (t_low−Uw)₊`. The text's `t`
bounds (line 137): `t = a−P−by` exact; `(1−gap)(A−P−b) ≤ t ≤ A−P−b`
(suffix `y_i ≥ 1−g* ≥ 1−gap`) ✓ (check A4).

**Code.** `children=u*pos(amin/R−H)+pos(P−u)*pos(amin/D−H)` (line 192):
`children.l ≤ children_true` ✓ (`u.l≤u_t`, `amin.l≤a_t`, `R.h≥R_t`,
`H.h≥H_t`, `P.l≤P_t`, `D.h≥D_t`). `bw` (line 195) and `Wplus` (line
214) `= H−children−u/r−logR(pos(P−u),R)−B*y/V` satisfy `.h ≥ W_t`
(each subtracted `.l` ≤ true; disjoint node sets) ✓. Line 216
subtracts `B*pos(T1*(1−gap)−U1*Wplus)/U1`: the subtracted amount's
`.l = B.l·e_low.l/U1.h ≤ b_t·e_t/U_t` (with
`e_low.l ≤ (t_low−U_tW_t)₊ ≤ e_t`), so the result's `.h ≥ W_t` ✓.
Lines 215/217 reject when `Wplus.h < W.l` — sound since
`Wplus.h ≥ W_t ≥ W.l` ✓.

## 6. S4 — m/W refinements of (2)–(3) (lines 138–147)

### 6.1 W lower bound and improved m (lines 138–139)

ORDER_ROWS gives `W ≥ log(1+t/(U+y−y_m))` (cited); `y−y_m = g*−h ≤
gap−h`, so `W ≥ log(1+t/(U+gap−h))`. Code line 213
`W=logR(T1*(1-gap),U1+gap−h)`: `W.l ≤ W_t` ✓ (`T1.l(1−ḡ) ≤ t_t`;
denominator `.h ≥ U_t+g*−h_t`).

The `m` formula `φ(t,U,ε)=t−U·log(1+t/(U+ε))` is increasing in `t`,
decreasing in `U`, **increasing** in `ε` (§5 of ../uniform-bounds;
check A5). Code line 212 `M=min(m.h, T1.h−U1.l*logR(T1.h,
U1.l+pos(gap−h).h))`: with `T1.h ≥ t_t`, `U1.l ≤ U_t`,
`ε_c=max(0,ḡ−h.l) ≥ g*−h_t`, the code expression is `≥ φ(t_t,U_t,
g*−h_t) ≥ e_t`, so `M.h ≥ e_t` ✓.

### 6.2 Restoring fN(yW−e) in (2) (lines 139–141)

ORDER_ROWS (2) divided by `K` rearranges exactly to

    C(1+H)/(K(1−b)) + hN + hNW + QN(yW−e) ≤ yp + (1+by)pe,

because `(h+Qy)NW − QNe = hNW + QN(yW−e)` and `yW−e = Σwα ≥ 0`.
Dropping `hNW ≥ 0` and restoring `fN(yW−e) ≤ QN(yW−e)` (`f=1−P≤Q`)
on the left keeps the inequality valid. Code lines 218–219:
`alpha=pos(y*W−M)` with `alpha.l ≤ (yW−e)_t` ✓ (`W.l≤W_t`, `M.h≥e_t`,
`yW−e≥0`); the predicate
`(zz/(1−B.l)+h*n−y*sl+f*n*alpha−sl*(1+B*y)*M).l>0` has
`zz.l ≤ C(1+H)/K` (grouped `C/K = d+(1+r+a)/K`, cf. §6.5),
`zz.l/(1−B.l) ≤ C(1+H)/(K(1−b_t))` (`B.l≤b_t`), `h·n.l ≤ h_tN_t`,
`(f·n·alpha).l ≤ f_tN_t(yW−e)_t`, and RHS `.h ≥ y_tp_t+(1+b_ty_t)p_te_t`
(`sl.h ≥ p_t`, `M.h ≥ e_t`) ✓ (§7).

### 6.3 The identity (lines 141–144)

    yW−fN(yW−e)+bpe = (fN+bp)t + [y(1−fN)−U(fN+bp)]W

verified exactly (substitute `e=t−UW`; check A5). The coefficient
`[y(1−fN)−U(fN+bp)]` can change sign, hence both `W` endpoints.

### 6.4 The two implementations and their directions

**ζ-grouped tests (cpp lines 191, 201, 221) — proved sound.** Each has
the form `E = LHS − y·nmax − z + sub − tail` with
`sub = f·n·pos(z−M)` (resp. `f·N·pos(w−m)`), `z = y·Wplus` (resp.
`y·bw`, `w`), and true counterpart
`true-E = LHS_t − y_t·nmax_t − ζ_t(y_tW_t) − tail_t` with
`ζ_t(z) = z − f_tN_t(z−e_t)₊` nondecreasing (`f_tN_t ≤ 1`). The key
step:

    sub.l = f.l·n.l·max(0, (z).l − M.h)
          ≤ f_t·N_t·max(0, (z).h − e_t)      (since (z).l ≤ (z).h,
                                                M.h ≥ e_t, f.l ≤ f_t,
                                                n.l ≤ N_t, all ≥ 0)

so the code's ζ-term `.h = (z).h − sub.l ≥ (z).h − f_tN_t((z).h−e_t)₊
= ζ_t((z).h) ≥ ζ_t(y_tW_t)` (ζ monotone, `(z).h = y.h·Wplus.h ≥
y_tW_t`). With `LHS.l ≤ LHS_t`, `(y·nmax).h ≥ y_tnmax_t`,
`tail.h ≥ tail_t` (each verified in §7), `E.l ≤ true-E` ✓. This covers
lines 191 (`w,N,m,slope`), 201 (`bw,n,m,sl`), 221 (`Wplus,n,M,B·sl`).

**`maxsum` test (cpp lines 234–237) — mechanically verified, analytic
proof open (OB-1).** The code evaluates the §6.3 identity form:
`mcoef=f*n+B*sl`, `wc=y*(1−f*n)−U1*mcoef`,
`maxsum=mcoef*min(tail.h,T1.h)+wc*I(W.l,Wplus.h)`, rejecting when
`(req1−y*nmax−maxsum).l>0`. Soundness needs `maxsum.h ≥ G_t` where
`G_t=(fN+bp)_t·t_t + [y_t(1−f_tN_t)−U_t(fN+bp)_t]·W_t`. The naive
sufficient condition `mcoef.h ≥ (fN+bp)_t` is **false in general**:
`n=pos(1−du/V)` is a proved *lower* bound on `N` (`du ≥ d`), so
`n.h ≥ N_t` does not follow, and in free-atom sampling
`mcoef.h < (fN+bp)_t` occurs in ~68% of draws. Nevertheless
`maxsum.h ≥ G_t` held in **all ~1.4×10⁵ exact rational free-atom
samples** (including biased regimes: `b_t<V_t`, very loose `du`, tight
widths, large `e_t`, free `Wplus.l`), because the same `n` enters
`wc=y(1−f·n)−U1·mcoef` with opposite sign and structurally compensates.
An analytic proof of the compensation was not completed; the precise
closing statement is in [OBJECTIONS.md](OBJECTIONS.md) OB-1. Note the
identical code exists in all three lineage variants
(`wave3/teamB_localization/verify_order_split.cpp` lines 183–186,
`drop-110` lines 235–238, `drop-uniform` lines 234–237), and
../uniform-bounds §9's direction inventory did not list this use of
`n`.

### 6.5 S5 — equation-(1) refinements (lines 149–158)

**Claim.** In (1), `(1+e)b` may be replaced by `(y+e)b` and
`d₀P[h+b(yW−e)]/D²` added on the left:

    need + d₀P[h+b(yW−e)]/D² ≤ (y+e)·b·P/D,                         (1r)

where `need = d₀(F+add) − 2(1+A−rH)[P−r·log(D/r)]` is the left side of
(1) minus its first right-side term.

**Derivation inputs (proved here).**
- `L−l = h+bα` (lines 36–38, 156): with `L=(v−c_{j−1})/(1−c_{j−1})`,
  `l=(v−c_j)/(xP_j)`, `α=(1−v)/(xP_j)`: `L = 1−(1−b)α`, `l = y−α`, so
  `L−l = h+bα ≥ bα` (check A4).
- Root slope saving (lines 153–155): ADJACENT_MARGIN's endpoint jump
  gives scaled slope at `c_{j−1}+` equal to
  `(1−a_{j−1})p_old + a_{j−1}K/D`; by (14) `p_old ≤ K/D` (scaled slope
  `xP_{j−2}n' ≤ xP_{j−2}KF/E = K/D` at `c_{j−1}−`), hence
  `(1−a_{j−1})p_old+a_{j−1}K/D ≥ p_old` and the two savings sum to
  `≥ h·p_old` (check A6).
- Low common parents: retained terms summed via `Σwα = yW−e`
  (lines 156–157), contributing the `b(yW−e)` part of the added term.

The base equation (1) itself (ORDER_SPLIT lines 33–47, via
ADJACENT_MARGIN/PREFIX_INTEGRAL/HYBRID_BOX §6) is **outside this
review's line range** and is cited, not re-derived (OB-2).

**Code lines 228, 233.** Line 228:
`(need+dl*P*(h+B*alpha)/sq(D)−(y+M)*B*P/D).l>0 → reject`.
Directions: `need.l ≤ need_t` — the subtracted term's `.h ≥
2(1+A_t−r_tH_t)(P_t−r_tL_t)` because
`r·log(1+P/r)` is Lipschitz in `P` with constant `r/(r+P) ≤ 1`
(check A6), so `g(r.l,P.h)−g(r_t,P_t) ≤ P.h−P_t`; the added term's
`.l = dl·P.l·(h+B·alpha).l/sq(D).h ≤ d₀P_t[h_t+b_t(yW−e)_t]/D_t²`
(`dl≤d₀`, `alpha.l ≤ (yW−e)_t`, `sq(D).h ≥ D_t²`); the RHS `.h =
(y+M).h·B.h·P.h/D.l ≥ (y_t+e_t)b_tP_t/D_t` ✓. Line 233 replaces `e`
by `stronger=min(M.h, pos(tail−U1*loW).h)` (still `≥ e_t`: `tail.h ≥
t_t`, `U1.l ≤ U_t`, `loW.l ≤ W_t`) and `(yW−e)` by
`pos(y*loW−stronger)` (`.l ≤ (yW−e)_t`) — same directions ✓ (check A6).

## 7. C++ direction table (drop-uniform source)

Every rejection predicate is `(LHS_lower − RHS_upper).l > 0`; soundness
requires each code `.l` ≤ true LHS and each code `.h` ≥ true RHS.

| C++ site | Bound | Required direction | Verified |
| --- | --- | --- | --- |
| gap loop `B=(H+c/A)/k` | `B` | `B.l ≤ (H+C/A)/K` | `H.l≤H`, `c.l≤C` (point), `A.h≥A`, `k.h≥K` ✓ |
| gap loop `rem` | `rem` | `rem.h ≥ rem_true` | `(D*B).l ≤ D_tB_t`, product `.l ≤` true ✓ |
| gap loop `m`, update | `m`, `gap` | `m.l ≤ m_true(ḡ)`; `rem/m(ḡ) ≥ g*` | `B.l≤B_t`, `du` point `≥d_t` in numerator with `D.h` denominators ✓; `m` decreasing ✓ |
| gap loop reject | `rem` | `rem.h<0 ⇒ infeasible` | `rem_true ≥ g*·m(g*) > 0` for feasible ✓ |
| `amin` | `a` lower | `amin.l ≤ a_t` | `(1−ḡ)A.l+ḡP.l ≤ (1−ḡ)A_t+ḡP_t ≤ a_t` ✓ |
| line 206 | first-drop tail | code `.l ≤` true LHS | `V.l≤V_t`, `(H+cc/A)/k` `.l ≤ (H+n̄_j)/K`, `n.l ≤ n₀,j/K`, `h.l ≤ h_t` ✓ |
| lines 184–185 | root rectangles | code `.l ≤` true root weight `≤ H_t` | per-term `.l` directions ✓ (§4) |
| line 186 `w` | `W` upper | `w.h ≥ W_t` | subtracted `.l` ≤ true ✓ |
| line 192 `children` | children lower | `children.l ≤ children_t` | factor directions ✓ (§5) |
| lines 195/214 `bw`,`Wplus` | `W` upper | `.h ≥ W_t` | subtracted `.l` ≤ true, `H.h ≥ H_t` ✓ |
| line 216 | `e` lower subtraction | result `.h ≥ W_t` | `X.l ≤ b_t·e_t/U_t` ✓ |
| lines 215/217 | `W` interval | `Wplus.h < W.l ⇒ infeasible` | `Wplus.h ≥ W_t ≥ W.l` ✓ |
| line 212 `M` | `e` upper | `M.h ≥ e_t` | `φ` monotonicity incl. increasing in `ε` ✓ |
| line 213 `W` | `W` lower | `W.l ≤ W_t` | argument directions ✓ |
| lines 218–219 | (2) restored | LHS `.l` ≤ true, RHS `.h` ≥ true | `zz` grouping, `alpha.l`, `sl.h`, `M.h` ✓ |
| lines 191/201/221 | ζ-grouped (3) | `E.l ≤ true-E` | **proved** (§6.4) ✓ |
| lines 234–237 `maxsum` | identity form of (3) | `maxsum.h ≥ G_t` | mechanical only (~1.4×10⁵ samples, 0 violations); OB-1 |
| lines 228/233 | (1r) | LHS `.l` ≤ true, RHS `.h` ≥ true | Lipschitz `g(r,P)`, factor directions ✓ (§6.5) |
| `req1` grouping (lines 190, 199–220) | LHS (2)/(3) | `req.l ≤ LHS_t` | `C/K=d+(1+r+a)/K` grouping valid since `(1+r+a)(1+H)/(1−b₀)−yH > 0` (proved: `≥(1+r+a)(1+H)−yH>0` as `1+r+a≥1≥y`, `a≥P>0`); negative-numerator division safe because the true grouped numerator is positive ✓ |

## 8. Exact gaps — cited inputs not re-derived here

1. TAIL_MOTION (1) itself (the variation proof), including `n̄ ≥ n₀`.
2. `n̄ ≥ C/a` (FULL_ORDER §1, "high equality … by monotonicity").
3. The raw-recursion lower bound `ν ≥ 1−d/L` at selected nodes
   (TERMINAL_GLOBAL unfolding; needs child scores ≥ 0, `δ<Kr`).
4. FULL_ORDER §1 (`g* < 3/20`, chamber premises) and the `P`-range
   (TOP_FLOOR/SPLIT_JOINT) — computer-verified chamber inputs.
5. ORDER_ROWS flow `e=t−UW` and rectangle `W ≥ log(1+t/(U+y−y_m))`
   (ORDER_ROWS lines 44–47; numerically verified by
   `verify_order_rows.py` over tie patterns).
6. TOP_FLOOR multiplier estimate and flow `Σ_nonroot wv=xa`
   (TOP_FLOOR (2) derivation; FIRST_GLOBAL).
7. DIAGONAL_TELESCOPING (14) (slope bound `n' ≤ KF/E`) used for
   `p_old ≤ K/D` and `p_j ≤ p`.
8. PREFIX_INTEGRAL `F`, `add` and the base equation (1) (ORDER_SPLIT
   lines 33–47), HYBRID_BOX §6 covariance loss `d₀` (lines 20–33),
   and the gain corrections of lines 88–101 — all outside lines
   102–158; their code sites (`need`, `dl`, `loss`, `gg`, `gd`,
   `invB` tests at cpp lines 222–227) were direction-spot-checked only.
9. ADJACENT_MARGIN's `B_i` structure underlying the root slope saving
   (only the endpoint-jump algebra was re-derived, §6.5).
10. The `maxsum` analytic direction proof (OB-1) — the one item inside
    lines 102–158 not fully closed analytically.

## 9. Checks

```sh
python3 -B verify_sharpenings.py
```

Stdlib only, exact rational arithmetic (`Fraction`), no floats in logic
checks. Part A verifies the §1 denominator identities, the S1
equivalence/quadratic/update validity, the S2 rectangle and subset
arguments, the S3 gain-multiplier/L−l/t identities, the S4 identity and
monotonicities, and the S5 jump/Lipschitz/direction algebra. Part B
searches for direction violations of the `maxsum` and ζ-grouped tests
under exactly the verified interval facts (free-atom sampling; zero
violations in the shipped seed). Part C parses the pinned drop-uniform
source for every predicted site and confirms all sharpening-range
rejections go through `.l>0` (or the `W`-interval comparison).
