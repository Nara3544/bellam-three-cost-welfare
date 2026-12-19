# EXPOSURE.md 独立監査

対象: [EXPOSURE.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/EXPOSURE.md)  
対象 SHA-256: `ed22522c0e24a9efe6db9384570befe801b6e1b52d328b860bf018d49794cc6a`  
監査開始版 `b7c01c0d1a1c6fde96e32a6d249494cc41f5ff0e025e29797b4ead027b82c8d8` から本文が更新されたため、以下の判定は上記の最新版を再監査したものである。

## 判定

**最新版は妥当（参照定理を前提）。** 本文の主要な導出、不等式の向き、adverse-tie と true welfare の規約に、反例・符号誤り・致命的な論理飛躍は見つからなかった。監査中に追加された対象 `K`・記法・high equality・`n_K(b)>0`・canonical maximizer の説明も、finite-support (B)–(F) と ADJACENT §2 の等号正規化に照らして整合する。残る留保は、`η` の十分小ささの条件を一括で明示する編集上の点と、参照先の ADJACENT、finite-support、SUPPORT、ordered-strip の定理そのものをこのレビューで再証明していない点である。

## 1. Welfare 規約との照合

[README.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/README.md)、[ADJACENT.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/continuous/ADJACENT.md)、[PREFIX_REDUCTION.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/prover/PREFIX_REDUCTION.md) の定義を突き合わせた。

- seller cost と buyer value は独立・非負・有限平均で、first-best welfare は正である。reserve `R≥0`、bid `p≥R`、受理確率は `F(p)=Pr(C≤p)`、利潤は `(v-p)F(p)` である。
- adverse tie は利潤最大化行動のうち受理確率最小のものを選び、最大利潤が零なら opt out を選ぶ。したがって (1) の等号では `c_j` が higher bid より選ばれ、`R=v` では opt out になるという本文の使い方は正しい。
- welfare は最終所有者の価値であり、取引不成立時には seller cost も計上する。gains-from-trade だけの比ではない。本文の「untraded cost が下がれば welfare が下がる」「`v=c_j` で moved rank が取引されれば welfare `v` は旧 no-trade cost に等しい」という記述は、この規約と整合する。
- `D=W*`、`L_R` を期待 loss、`λ=1-γ_k` とすれば、最小化問題は全 `R` で `L_R≥λD` となる worst case を扱う。費用を下げて `D` が減り `L_R` が減らないなら loss 比は増え、welfare guarantee は下がるという本文の矛盾の向きも正しい。

高値を 1 にする共通スケーリングは bid・reserve・cutoff を同じ倍率で写し、利潤順序、adverse tie、welfare 比を保つ。`c_0=0` の正規化では、finite-support の original mean と prover の shifted mean `M` は一致する。

## 2. Finite exposure の証明

[EXPOSURE.md:3-37](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/EXPOSURE.md:3) の中心主張を、費用 `c_j` を `c_j-η` に移す変更について型ごとに再導出した。

1. **`v>c_j`。** (1) を満たす buyer がいないという仮定から、各 supported `v` について、ある `l>j` が旧 bid `c_j` に厳密に勝つ。有限台なので、十分小さい `η` でこの厳密優位は `(v-c_j+η)F_j` に対しても保たれる。変更 bid `p∈[c_j-η,c_j)` は新受理確率 `F_j` を持ち、その利潤は高々 `(v-c_j+η)F_j` なので、feasible なら同じ higher bid に厳密に支配される。旧最適 bid が変更区間にあったとすると、新利潤は旧利潤より大きく、higher bid は新利潤にも厳密に勝つので旧最適性に矛盾する。旧 bid `c_j` も同様に排除される。よって新旧の最適行動は不変 bid の間で一致し、trade rank は変わらない。first best は `v>c_j` で不変なので、loss は減らない。
2. **`v<c_j`。** `η<c_j-v` なら moved cost も変更 bid も依然として `v` より高く、正利潤の変更 bid はない。moved rank は取引されず、実現 welfare と first best がともに `f_jη` だけ下がるので、loss は変わらない。
3. **`v=c_j`。** `R≥v` では双方 opt out で、first best は不変のまま実現 welfare は下がる。`R<v` では正利潤の bid が存在する。`R≤c_{j-1}` では `c_{j-1}` の利潤 `(c_j-c_{j-1})F_{j-1}` が、十分小さい `η` に対して変更 bid の上界 `ηF_j` を上回り、変更 bid は新旧とも最適になりえない。`R>c_{j-1}` では feasible bid はすべて lower rank を取引済みで、higher rank は `v=c_j` より高く取引されない。moved rank は旧では no-trade cost `v`、新では取引なら `v`、無取引なら `v-η` なので、実現 welfare は増えない。したがってこの場合も loss は減らない。

集約すると、新 first best `D'` と新 loss `L'_R` は `L'_R≥L_R≥λD` を満たす。`v<c_j` に正質量があるなら `D'<D` なので

    L'_R/D' ≥ λD/D' > λ,

となり、より悪い welfare ratio を持つ k-cost pair が得られて最小性に矛盾する。そうでなければ `D'=D` で、変更 pair も最小化する。

このとき moved positive cost は最小 supported buyer value より厳密に低い。[SUPPORT.md §3](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/continuous/SUPPORT.md) の点ごとの比較は、固定 seller の canonical reserve law と worst buyer の tightness から得られる正の下界と、全 reserve での `L_R≥λD` だけを使うので、有限 `k` の attaining pair にも適用できる。最小 buyer value 未満の cost を 0 にまとめれば台は高々 `k-1` で、specific pair の best ratio は `γ_k` 以下である。ゆえに `γ_{k-1}≤γ_k` となり、ADJACENT の `γ_k<γ_{k-1}` に矛盾する。この support 削減の向きも正しい。

**η についての補足:** `η` には、cost order を保つ gap、`D'>0`、有限個の厳密利潤 gap、および `v=c_j` 用の上界も一括して課すと明確である。本文の「sufficiently small η」で充足可能だが、最初の `η` の文だけではこれらの条件がすべて見えない。

## 3. One-high buyer からの帰結

prover の記法を明示的に補うと、`q=f_0`、`P_i=q/F_i`、`Y_i=(1-c_i)/P_i` であり、

    (1-c_i)F_i=qY_i,    F_m=1.

(1) を `l>j` について変形すると、まさに `v≤V_j` である。したがって exposing buyer は `(c_j,V_j]` になければならず、`V_j<1` なら高値 1 は expose できないので、ADJACENT §2 の low value 上界 `b=θ_m(1)` から `c_j<b` が従う。

また、`j<m` について、高値での bypass は

    V_j<1  ⇔  Y_j < max_{l>j}Y_l

と同値である（`j=m` では `V_m=∞` で bypass はない）。`Y_{m-1}<Y_m` なら rank `m-1` は high bypass で、一方 `[c_{m-1},c_m)` の各 bid は高値で `c_m` に厳密に負けるので `b≤c_{m-1}` となる。これは直前の `c_{m-1}<b` と矛盾する。よって `Y_{m-1}≥Y_m` は正当である。

この順序から `c_{m-1}≤b<c_m` が出る。区間 `[c_{m-1},c_m)` では reserve bid と top bid の比較だけが残り、adverse tie により等号でも top cost は miss されるので、cutoff は正確に

    (1-b)F_{m-1}=1-c_m,
    b=1-(1-c_m)/F_{m-1}.

`c_i≥b` の positive cost が high bypass なら直前の結果から `c_i<b` となるので矛盾する。したがって高値利潤が suffix maximum であるという意味での high contact という主張も成り立つ。

## 4. Canonical tree と penultimate hole

[finite-support/THEOREM.md (F)](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/finite-support/THEOREM.md) の再帰では、子 cutoff は親 value より厳密に小さい cost 以下なので、子孫 value は branch の第一 child value 以下に留まる。高値では `θ_1(1)≤...≤θ_m(1)` である。したがって、`[c_j,c_l)` の全 bid が高値で `≥c_l` の bid に負けるなら、`R>c_j` で `c_l` を miss する最適 bid は存在せず、`θ_l(1)≤c_j` である。rank `≤l` の first-level branch とその子孫はすべて `≤θ_l(1)≤c_j` なので、bypassed `j` の exposing low buyer は rank `>l` の branch に限定されるという推論は正しい。

`m≥3`、`j=m-2` の場合、rank `m-1` の contact と bypass から `Y_j<Y_{m-1}` が出る（higher rank は `m-1,m` のみで、`Y_{m-1}≥Y_m` を使う）。よって `θ_{m-1}(1)≤c_j` で、露出可能な branch は rank `m` だけになる。top branch の canonical root `u` は `u≤b<c_m` を満たす。

- `u>V_j` なら、ある higher cost bid が `c_j` に厳密に勝つ。exposure の存在から `V_j>c_j` なので `u>c_j` であり、`u<c_m` と合わせると、その bid は `c_m` ではありえず `c_{m-1}` である。正利潤の `c_j` bid に `c_{m-1}` が厳密に勝つことから `u>c_{m-1}` でもあり、`θ_{m-1}(u)≤c_j` となる。したがって子孫もすべて `c_j` 以下になる。
- `u≤c_j` なら root も子孫も expose できない。
- 残る `c_j<u≤V_j` では root 自身が (1) を満たす。

canonical (F) の root は `Ψ(u)=N(b)` を達成する `u≤b` なので、prover の正規化では `n_K(u)=n_K(b)=ψ_K(u)` である。各 maximizer が worst buyer を与えるという ADJACENT §2 の等号時の cancellation を使えば、すべての maximizing choice に同じ制約が適用できる。したがって、`min(b,V_j)<t≤b` で `ψ_K(t)<n_K(b)`、および `n_K(c_j)<n_K(b)` が従う。後者で earlier equal maximum を選べるのは、positive canonical maximum が達成されることと、top branch が expose buyer を持つことから `n_K(b)>0` であることによる。

最後に、envelope が `b` まで狭義増加なら maximizer は `u=b` に限られ、`b≤V_j` である。(1) を buyer value `b`、`l=m-1` で書くと

    (b-c_j)F_j ≥ (b-c_{m-1})F_{m-1}.

`j=m-2` より `F_{m-1}-F_j=f_{m-1}` なので、これを整理した

    (1-c_{m-1})F_{m-1}-(1-c_j)F_j ≤ (1-b)f_{m-1}

も代数的に一致する。狭義増加は追加仮定であり、unordered seller について ordered-strip theorem から導いたものではないという本文の留保は必要かつ正しい。

## 5. 最新版で確認した補完と残るスコープ

1. **対象 `K` と記法は補完済み。** 最新版は minimizing pair の `τ=γ_k`、`λ=1-γ_k`、`K=τ/λ` を明示し、`θ_i=T_i`、`n_K=N/λ`、`ψ_K=Ψ/λ`、`P_i=q/F_i`、`Y_i=(1-c_i)/P_i`、high contact と bypass を定義している。本レビューはこの等号 canonical envelope として検証した。PREFIX_REDUCTION の strict high violation (`γ_k<τ`) の `S>1` witness と混同してはならない。
2. **Canonical の正値性と maximizer も補完済み。** 追加された high equality `Σ f_i(1-c_i)n_K(θ_i(1))=1` は、ADJACENT §2 の `ΣΔ_i(H)N(T_i(H))=λH` を `H=1`、`N=λn_K` で正規化したものである。`θ_i(1)≤b`、`n_K` の非負性と単調性から、`n_K(b)=0` なら左辺が零になるので `n_K(b)>0` が従う。positive cost で preceding interval の値を使う約束、upper semicontinuity と零への発散による positive maximum の達成、各 maximizer が (E) を満たすこと、および等号時の cancellation で worst buyer を得ることも、finite-support (C)–(F) と ADJACENT §2 に整合する。
3. **残る編集上の推奨。** `η` には、cost order を保つ gap、`D'>0`、有限個の厳密利潤 gap、および `v=c_j` 用の上界を一括して課すと読みやすい。本文の「sufficiently small η」で充足可能であり、反例が見つかったという意味ではない。
4. **クレームを広げないこと。** 本文は nonterminal hole の存在を排除せず、unordered seller の狭義増加も主張していない。この限界は維持すべきである。外部定理の証明・形式化・数値証明をこのレビューが追加で保証するものでもない。

## 補助チェック（証明の代替ではない）

Python の `Fraction` による決定論的乱数 seller で、adverse optimal bid を直接列挙し、(1) と reserve `c_j` での bid の同値性、`V_j` の変形、最後の二 rank の順序下での `b` の cutoff、最終不等式の代数的同値性を検査した。**2,503 件 PASS** である。これは任意 seller についての補助検査であり、attaining pair に固有の exposure 主張や外部定理の証明を数値で置き換えるものではない。

## 結論

**最新版の数学的な中心は採用できる（参照定理を前提）。** 対象 `K`、記法、canonical の等号・正値性・端点条件は本文で補完済みである。非終端 hole の不存在や unordered seller の envelope 狭義増加を、この文書から読み取ることはできない。
