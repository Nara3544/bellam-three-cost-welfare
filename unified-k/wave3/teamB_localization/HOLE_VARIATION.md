# Local variations at the last bypassed rank

Work at a minimizing adverse pair with k distinct seller costs
0=c₀<…<c_m, m=k−1, and a finite worst buyer, high value scaled to 1
(EXPOSURE.md; such pairs exist by ../../../continuous/ADJACENT.md and
../../../finite-support/THEOREM.md). Write Fᵢ for cumulative
probabilities, q=F₀, Pᵢ=q/Fᵢ, Yᵢ=(1−cᵢ)/Pᵢ, fᵢ=Fᵢ−Fᵢ₋₁,
λ=1−γ_k, K=γ_k/λ, n_K=N/λ, ψ_K=Ψ/λ. Let θᵢ(v)=Tᵢ(v) be the
pre-shutdown cutoff for missing rank i and b=θ_m(1)<c_m. Recall

    Vⱼ = min_{l>j} (F_l c_l−Fⱼ cⱼ)/(F_l−Fⱼ)   (empty min = ∞),

condition (1) at rank j asks for a supported buyer in (cⱼ,Vⱼ], a high
contact means Vⱼ≥1 (equivalently Yⱼ≥max_{l>j}Y_l), and a bypass (hole)
means Vⱼ<1 (equivalently Yⱼ<max_{l>j}Y_l). Rank m is never bypassed and
Y_{m−1}≥Y_m (EXPOSURE.md), so every hole is nonterminal: j≤m−2.

Assume at least one nonterminal hole exists and let

    j* = max{ j : Vⱼ < 1 }

be the **last bypassed rank**. This note proves new necessary conditions
at j*, gives two exact local perturbations that remove the bypass, and
derives a strict canonical-envelope inequality that generalizes the
penultimate-hole bound of EXPOSURE.md to an arbitrary last bypassed
rank. All ties are handled under the adverse rule (smallest acceptance
probability among profit maximizers; opt out at zero optimal profit).

## 1. Structural conditions at the last bypassed rank

**(N1) Ordered suffix.** Y_{j*+1} ≥ Y_{j*+2} ≥ … ≥ Y_m.

*Proof.* Every l>j* is a high contact (j* is the last bypass), so
Y_l ≥ max_{r>l} Y_r for each l>j*. Chaining gives the claim. ∎

**(N2) The exposure threshold is set by the adjacent rank.**

    V_{j*} = (F_{j*+1}c_{j*+1} − F_{j*}c_{j*})/f_{j*+1}
           = c_{j*+1} + (F_{j*}/f_{j*+1})(c_{j*+1}−c_{j*})  >  c_{j*+1}.

*Proof.* Write V_{j*}^{(l)} = (F_l c_l−F_{j*}c_{j*})/(F_l−F_{j*})
= 1 − q(Y_l−Y_{j*})/(F_l−F_{j*}). For l>j*+1, (N1) gives
Y_l ≤ Y_{j*+1} and F_l−F_{j*} ≥ f_{j*+1}, hence

    (Y_l−Y_{j*})/(F_l−F_{j*}) ≤ (Y_{j*+1}−Y_{j*})/(F_l−F_{j*})
                              ≤ (Y_{j*+1}−Y_{j*})/f_{j*+1},

so V_{j*}^{(l)} ≥ V_{j*}^{(j*+1)}. The minimum is attained at l=j*+1.
The closed form follows from F_{j*+1}=F_{j*}+f_{j*+1}, and the strict
inequality from F_{j*}>0, f_{j*+1}>0, c_{j*+1}>c_{j*}. ∎

In particular the bypass at j* is equivalent to the adjacent inversion
Y_{j*} < Y_{j*+1}, and the exposure interval (c_{j*},V_{j*}] always
extends strictly above c_{j*+1}. Any buyer value in (c_{j*},c_{j*+1}]
satisfies (1) trivially (all higher bids earn nonpositive profit), so a
*genuine* exposing buyer must lie in (c_{j*+1}, min(V_{j*},b)].

**(N3) Cutoff jump.**

    θ_{j*+1}(1) ≤ c_{j*}  <  c_{j*+1} ≤ θ_i(1)   for every i ≥ j*+2.

*Proof.* At v=1 and reserve R∈[c_{j*},c_{j*+1}), every feasible bid
p∈[R,c_{j*+1}) has acceptance F_{j*} and profit (1−p)F_{j*}
≤ (1−c_{j*})F_{j*} = qY_{j*} < qY_{j*+1} (bypass via (N2)). The bid
c_{j*+1} earns qY_{j*+1}. Every higher cost bid c_l, l>j*+1, earns
qY_l ≤ qY_{j*+1} by (N1); on a tie the adverse rule selects the
smallest acceptance F_{j*+1}<F_l, so c_{j*+1} wins. Bids strictly
between consecutive costs are dominated by the lower cost. Hence the
unique adverse optimal bid throughout [c_{j*},c_{j*+1}) is c_{j*+1}.
It covers rank j*+1, so θ_{j*+1}(1)≤c_{j*}; it misses every rank
i≥j*+2, so [c_{j*},c_{j*+1})⊆I_i(1) and θ_i(1)≥c_{j*+1}. ∎

**(N4) Exposure descends from rank ≥ j*+2.** The exposing buyer v* of
condition (1) at j* satisfies v*∈(c_{j*}, min(V_{j*},b)] and lies in a
first-level canonical branch of some rank i≥j*+2; in particular
v* ≤ θ_i(1).

*Proof.* By EXPOSURE.md the finite exposure theorem applies to *any*
finite worst buyer, so v* exists. Since V_{j*}<1, v*≠1, and all low
values are ≤b (ADJACENT §2), giving v*≤min(V_{j*},b). The worst buyer
is δ_1+Σ_i Δ_i(1)Q_{θ_i(1)} (normalized), and supp(Q_x)⊆(0,x] because
the root u≤x and child thresholds T_l(u)≤c_l<u decrease along edges
(THEOREM.md (F)). By (N3) and nested cutoffs, θ_i(1)≤θ_{j*+1}(1)≤c_{j*}
for all i≤j*+1, so those branches cannot contain v*>c_{j*}. Hence
v*∈supp(Q_{θ_i(1)}) for some i≥j*+2 and v*≤θ_i(1). ∎

**(N5) Nonempty exposure interval.** c_{j*} < min(V_{j*}, b).

*Proof.* V_{j*}>c_{j*+1}>c_{j*} by (N2); b>c_{j*} because a bypassed
rank satisfies cⱼ<b (EXPOSURE.md: the exposing buyer lies in
(cⱼ,Vⱼ] and all low values are ≤b). ∎

## 2. Strict canonical-envelope inequality (main result)

**(N6)** There exists a rank i ≥ j*+2 with

    N(θ_i(1)) > N(c_{j*}).

For every such i, **all** maximizers u∈(0,θ_i(1)] of Ψ on (0,θ_i(1)]
(i.e. Ψ(u)=N(θ_i(1))) satisfy u > c_{j*}. Consequently

    N(c_{j*}) < N(b)        (equivalently n_K(c_{j*}) < n_K(b)).

This generalizes EXPOSURE.md's penultimate-hole bound n_K(cⱼ)<n_K(b)
from j=m−2 to an arbitrary last bypassed rank, and localizes *where*
the envelope must rise: on some branch of rank ≥j*+2 every canonical
maximizer lies strictly above c_{j*}.

*Proof.* By EXPOSURE.md, every combination of canonical maximizer
choices (one u_i per missed rank i) satisfies (E) and yields, by
cancellation against the high equality Σfᵢ(1−cᵢ)n_K(θᵢ(1))=1, a finite
worst buyer; and condition (1) holds for every finite worst buyer.

Suppose for contradiction that N(θ_i(1)) ≤ N(c_{j*}) for **all**
i≥j*+2. Since θ_i(1)≥c_{j*+1}>c_{j*} (N3) and N is nondecreasing,
already N(θ_i(1))≥N(c_{j*}); hence N(θ_i(1))=N(c_{j*}) for all i≥j*+2.

*Case N(c_{j*})=0.* Then N(θ_i(1))=0 for all i≥j*+2, and for i≤j*+1
also N(θ_i(1))≤N(c_{j*})=0 by (N3). So N(θ_i(1))=0 for every i, every
Q_{θ_i(1)}=0 (THEOREM.md (F): Q_x=0 when N(x)=0), and the worst buyer
is δ_1 alone. But 1>V_{j*}, so no supported value lies in
(c_{j*},V_{j*}], contradicting condition (1) at j*.

*Case N(c_{j*})>0.* By upper semicontinuity of Ψ and its divergence to
−∞ at 0 (THEOREM.md (C)), the maximum max_{t∈(0,c_{j*}]}Ψ(t)
= N(c_{j*}) is attained at some u'∈(0,c_{j*}]. For each i≥j*+2,
Ψ(u')=N(c_{j*})=N(θ_i(1))=max_{t∈(0,θ_i(1)]}Ψ(t) and
u'≤c_{j*}<θ_i(1), so u' is a valid maximizer for branch i. Choose
u_i=u' for all i≥j*+2; for i≤j*+1 any maximizer satisfies
u_i≤θ_i(1)≤c_{j*} (N3). Every low value of the resulting worst buyer
is then ≤c_{j*} (each branch's values are ≤ its root, descendants
smaller). The only supported value above c_{j*} is 1, and 1>V_{j*}.
So no supported buyer satisfies condition (1) at j* — contradiction.

Both cases contradict, so some i≥j*+2 has N(θ_i(1))>N(c_{j*}). For such
i, any maximizer u obeys Ψ(u)=N(θ_i(1))>N(c_{j*})≥Ψ(t) for all
t≤c_{j*}, forcing u>c_{j*}. Finally θ_i(1)≤θ_m(1)=b and N nondecreasing
give N(c_{j*})<N(θ_i(1))≤N(b). ∎

*Tie handling.* (i) If several maximizers tie on (0,θ_i(1)], the
argument needs only that *one* choice per branch is selectable; when
N(θ_i(1))=N(c_{j*}) the point u'≤c_{j*} is among the tied maximizers,
so the adverse selection u_i=u' is legitimate. (ii) The exposing
interval is closed at V_{j*} (condition (1) is weak), so v*=V_{j*} is
allowed. (iii) Ties Y_l=Y_{j*+1} in the ordered suffix (N1) are
permitted; (N3) uses the adverse rule to keep c_{j*+1} optimal.
(iv) θ_i(1)=0 branches contribute Q_0=0 and are irrelevant.

## 3. Two exact local perturbations that remove the bypass

Both perturbations keep all k costs distinct and positive-massed.

**(P1) Mass transfer (costs fixed).** Move mass ε from rank j*+1 to
rank j*: f_{j*}↦f_{j*}+ε, f_{j*+1}↦f_{j*+1}−ε. Then F_{j*}↦F_{j*}+ε,
all other Fᵢ, all costs, and q are unchanged, so only P_{j*} and Y_{j*}
move:

    Y_{j*} ↦ Y_{j*} + (1−c_{j*})ε/q,     M ↦ M − ε(c_{j*+1}−c_{j*}).

The bypass gap Y_{j*+1}−Y_{j*} shrinks by (1−c_{j*})ε/q and closes
**exactly** at

    ε* = F_{j*}(Y_{j*+1}−Y_{j*})/Y_{j*} = q(Y_{j*+1}−Y_{j*})/(1−c_{j*}).

*Feasibility.* ε*>0 (bypass) and ε*<f_{j*+1} strictly, because
ε*<f_{j*+1} ⟺ F_{j*}Y_{j*+1}<Y_{j*}F_{j*+1} ⟺ c_{j*+1}>c_{j*}.
So rank j*+1 keeps positive mass and all k costs survive. At ε=ε* the
new Y_{j*}' equals Y_{j*+1}: the bypass becomes a tie, and under
adverse ties at reserve c_{j*} the high buyer then bids at rank j* (acceptance F_{j*}'
< F_{j*+1}), missing j*+1. The seller mean strictly falls by
ε*(c_{j*+1}−c_{j*})>0.

*Limitation.* The transfer weakly raises the best attainable profit:
π_{j*}(v)=(v−c_{j*})F_{j*} changes by ε(v−c_{j*}), reserve bids on
[c_{j*},c_{j*+1}) change by ε(v−R), and all other profits are
unchanged. Bids above v need not improve, but opting out is feasible.
First best weakly falls. Realized welfare can fall as well: at reserve
c_{j*} the high buyer now misses j*+1 with positive remaining mass.
The net effect on the loss ratio is ambiguous and (P1) alone
does not yield a contradiction. Combining (P1) with (N6) — the
envelope must strictly rise above c_{j*} — is the open step.

**(P2) Cost lowering (masses fixed).** Lower c_{j*} to

    c̃_{j*} = 1 − P_{j*}Y_{j*+1}  (< c_{j*}).

Then (1−c̃_{j*})F_{j*} = P_{j*}Y_{j*+1}F_{j*} = qY_{j*+1}
= (1−c_{j*+1})F_{j*+1}: the high buyer is exactly **tied** between
ranks j* and j*+1, and, provided ordering holds, at reserve c̃_{j*}
the adverse rule selects c̃_{j*} (smaller
acceptance F_{j*}), so the bypass is removed and rank j*+1 becomes
missed at v=1. Also c̃_{j*}<c_{j*+1} (since P_{j*}>P_{j*+1}) and the
mean falls by f_{j*}(c_{j*}−c̃_{j*})>0. This is the rank-j* component
of the contact projection Ỹ_{j*}=max_{r≥j*}Y_r=Y_{j*+1} of
PROJECTION_AND_VARIATION.md §1.1 (the suffix is already ordered by
(N1)).

*Ordering constraint.* c̃_{j*}>c_{j*−1} holds iff
(1−a_{j*})Y_{j*+1}<Y_{j*−1}; this is **not** automatic (it fails on
about 44% of random sellers with a hole). When it fails the
perturbation cascades to lower ranks, and Theorem 1.2 of
PROJECTION_AND_VARIATION.md shows the full contact projection can
strictly decrease S off the minimizing cone — so (P2) also does not
directly exclude holes.

## 4. What is proved vs. open

Proved here (and exact-rational verified, §5): (N1)–(N5), the strict
envelope inequality (N6) with its branch localization, and the exact
closing perturbations (P1), (P2) with their feasibility/ordering
conditions. The combination that would **exclude** every nonterminal
hole — turning (N6) into a contradiction against the high equality,
e.g. by adjoining the (P1) mass variation to the adjoint identity
∂S_raw/∂cⱼ=−fⱼJⱼ of PROJECTION_AND_VARIATION.md (6) — remains open.
(N6) is a necessary condition for a hole, not yet an exclusion.

## 5. Exact rational verification (auxiliary, not a proof)

Ephemeral Python 3.12 `fractions.Fraction` checks (zero floats) on
random sellers with at least one bypassed rank:

- (N1) ordered suffix, (N2) V_{j*}=adjacent value=closed form>c_{j*+1},
  bypass ⟺ Y_{j*}<Y_{j*+1}: **2975/2975 PASS**.
- (N3) unique adverse optimal bid on [c_{j*},c_{j*+1}) equals c_{j*+1}:
  **2975/2975 PASS**; direct grid computation of θᵢ(1) confirms
  θ_{j*+1}(1)≤c_{j*}, θ_i(1)≥c_{j*+1} (i≥j*+2), θ nested: **210/210 PASS**.
- (P1) 0<ε*<f_{j*+1}, Y_{j*}'=Y_{j*+1} exactly, ΔM<0: **2975/2975 PASS**.
- (P2) (1−c̃_{j*})F_{j*}=(1−c_{j*+1})F_{j*+1} (exact tie), c̃_{j*}<c_{j*+1},
  c̃_{j*}<c_{j*}: **2975/2975 PASS**; the ordering c̃_{j*}>c_{j*−1}
  fails on 1321/2975 (the stated limitation, not a counterexample to
  (P2)'s tie property).

These checks concern arbitrary sellers, not only minimizing pairs; they
validate the algebra and bid comparisons, not (N6), whose proof is
given in §2.

---

### 日本語サマリー（Japanese summary）

本noteでは、最小化 adverse pair において「最後のバイパスランク
j* = max{j : V_j < 1}」（非終端ホールのなかで最大のもの）に局所的な
質量・費用摂動を試み、より強い必要条件を証明した。

**証明した構造条件（N1)–(N5）:**
- (N1) j* より上の suffix は順序付き: Y_{j*+1} ≥ … ≥ Y_m。
- (N2) 露出閾値は隣接ランクで決まる:
  V_{j*} = c_{j*+1} + (F_{j*}/f_{j*+1})(c_{j*+1}−c_{j*}) > c_{j*+1}。
  したがってバイパスは隣接逆転 Y_{j*} < Y_{j*+1} と同値。
- (N3) カットオフのジャンプ:
  θ_{j*+1}(1) ≤ c_{j*} < c_{j*+1} ≤ θ_i(1)（i ≥ j*+2）。
  高値 v=1 では [c_{j*},c_{j*+1}) 上の最適入札は一意に c_{j*+1}
  （adverse tie でも最小受理確率により c_{j*+1} が勝つ）。
- (N4) j* を露出する買い手はランク ≥ j*+2 の第一レベル枝から降りる。
- (N5) 露出区間 (c_{j*}, min(V_{j*},b)] は常に非空。

**主結果（N6）:** ある i ≥ j*+2 が存在して N(θ_i(1)) > N(c_{j*})。
そのような i では (0,θ_i(1)] 上の Ψ の最大化点 u は**すべて**
u > c_{j*} を満たす。したがって N(c_{j*}) < N(b)（同値に
n_K(c_{j*}) < n_K(b)）が厳密に成り立つ。これは EXPOSURE.md の
penultimate hole（j=m−2）に対する n_K(c_j)<n_K(b) を、任意の最後の
バイパスランクへ一般化し、かつ「どの枝で」envelope が持ち上がるかを
特定する。証明は「すべての最大化点の選び方が worst buyer を与え、
有限露出定理は任意の有限 worst buyer に適用される」ことを用い、
N(c_{j*})=N(b) なら全枝の最大化点を c_{j*} 以下に選べて条件 (1) が
破綻することによる背理法である。タイ（最大化点の複数性、V_{j*} での
等号、suffix 内の等号、θ_i(1)=0 の枝）はすべて明示的に処理した。

**二つの局所摂動（バイパスをちょうど消す）:**
- (P1) 質量移動: ランク j*+1 から j* へ ε* =
  F_{j*}(Y_{j*+1}−Y_{j*})/Y_{j*} を移すと Y_{j*}'=Y_{j*+1} と
  まったく一致しバイパスが閉じ、常に実行可能（0<ε*<f_{j*+1}）で、
  平均費用 M は厳密に減少する。ただし全入札利潤が弱く増加するため
  loss 比への正味効果は曖昧で、単独では矛盾に至らない。
- (P2) 費用低下: c_{j*} を c̃_{j*}=1−P_{j*}Y_{j*+1} まで下げると
  高値買い手がランク j* と j*+1 でちょうど無差別となり、adverse tie
  で c̃_{j*} が選ばれてバイパスが解消する。順序条件
  c̃_{j*}>c_{j*−1}（同値に (1−a_{j*})Y_{j*+1}<Y_{j*−1}）は自動では
  なく、成り立たない場合は下位ランクへカスケードする。

**検証:** 厳密有理数演算（float なし）により、(N1)–(N3)、(P1)、(P2) の
代数・入札比較をランダム seller で確認（2975/2975 PASS、θ ジャンプの
直接計算 210/210 PASS）。これは補助検査であり、(N6) の証明は §2 の
論証による。

**未解決:** (N6) を高値等式 Σfᵢ(1−cᵢ)n_K(θᵢ(1))=1 への矛盾へ変換し
非終端ホールを完全に排除すること（例: (P1) を adjoint 恒等式
∂S_raw/∂cⱼ=−fⱼJⱼ に接続する）は今後の課題である。(N6) はホールの
存在のための「より強い必要条件」であり、現時点では排除（exclusion）
ではない。
