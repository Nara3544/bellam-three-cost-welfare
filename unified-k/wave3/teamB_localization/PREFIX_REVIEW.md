# PREFIX_REDISTRIBUTION 独立監査

## 判定

finite-support/THEOREM.md の adverse-welfare 規約に照らし、乗数積・カーネル・符号・ソート界・adverse tie の5点を独立に検証した。主張 (1)、同時強化界、inductive filter のいずれも導出が成立し、誤りは見つからなかった。参照パス `../../../finite-support/THEOREM.md` の実在も確認。同ディレクトリの `verify_redistribution.py` を実行し PASS（42964 reserve/value/deletion cases）。

## 照合した5点

1. **乗数積** — 降順削除の各ステップで「ランク i≤j の現時点質量が fᵢλ（共通因子）」という不変量が保たれることを確認した。これから受理関数 A(q) は q<cⱼ で Fⱼ/F_{j−1} 倍、q≥cⱼ で 1 倍され、総乗数 M(q)=Π_{j∈D, cⱼ>q} Fⱼ/F_{j−1} は正かつ bid 価格について非増加。スクリプトの累積質量 identity（`sum(g[:i+1]) == F[i]*prod(...)`）とも一致。
2. **カーネル** — πⱼ の再帰（original weights fᵢ/F_{j−1}）が「元の質量 fⱼ の最終分布」を正しく追跡することを上記の不変量から証明でき、スクリプトの質量一致 assert とも一致。dⱼ(v)≥0（πⱼ の台は cⱼ 未満の retained rank のみ）。W*'=W*−Σ_{j∈D}fⱼE dⱼ(V) を代数的に確認。
3. **符号** — (1) の「積分→R について inf→inf_R L'_R≤(1−g)W*'」という導出は符号を含め正当。D={1} で MERGE_ZERO.md の (1) と完全に一致（π₁=δ_{c₀}, d₁(v)=(c₁−v)₊, g=γ_{k−1}）。A_D(v,p)≤Σfⱼ(v−cⱼ)₊ が点ごと成り立つので、ΣfⱼE(V−cⱼ)₊ を sup_R E A_D(V,p_R(V)) に置き換える「stronger」版は確かに強化である。A_D は負になりうる（再分配が損失を増やす場合）が、不等式 L_R−L'_R≤A_D 自体は有効（slack は (p',p] の retained rank の追加損失）。
4. **ソート界** — D を最小 r 個の zⱼ のランクとして (1) を g=γ_{k−r} で適用する導出は正当。(V−cⱼ)₊≤(1−cⱼ)V（V≤1, cⱼ<1）と EV≤W* を確認。cⱼ≥1 のランクは単独削除が fⱼ·0>(γ_{k−1}−τ)W*>0 を強いるので r=1 で排除される、という記述も正しい。zⱼ=fⱼ(1−cⱼ)=q aⱼYⱼ の恒等式も ORDERED_BUYER.md のパラメータ化（fⱼ=qaⱼ/Pⱼ, 1−cⱼ=PⱼYⱼ）で確認。
5. **Adverse ties** — R<v で旧最適利潤が正、最小旧最大化 bid p が乗算後も全 q>p を支配（相手の利潤が非正か、乗数が弱小）、したがって新 adverse bid ≤p（旧 bid が削除ランクの cost だった場合も、価格 p は新問題で実行可能なので論証は有効）、R≥v で両者 opt out、旧 missed の retained rank は新問題でも missed のまま — を各々確認。opt-out 状態も保存される（R<v ⟺ 双方が bid）。

## 留保（軽微・適用範囲の注記）

- R≥0 が明示されていない（「old optimal profit is positive」は A(R)≥f₀>0 を使う）。THEOREM.md の正規化では shifted reserve ≥0 であり、c₀=0 が最小 cost なので負の reserve は支配される — 実害なし。
- W_R が文中で定義されていない。W_R=W*−E[L_R(V)] であり、最適 bid は q≤v または受理確率 0 なので悪い取引は起きず loss=missed gains — THEOREM.md の tie lemma と整合する。
- γ の添字は ALL-K.md の定義（γ_m＝m 個の distinct cost を持つ seller と任意 buyer に関する sup_R welfare ratio の inf）と整合。merged seller はちょうど n=k−|D| 個の distinct cost・正質量なので γ_n の適用は有効。
- r≥2 のソート界が nonvacuous であるには γ_{k−r}≥γ_{k−1}（cost 数についての弱単調性）が必要だが、リポジトリ内にその証明は見当たらない（ALL-K.md は真の γ_k の厳密単調性を明示的に留保している）。また仮定 ρ<γ_{k−1} は ρ≥γ_k と合わせて γ_k<γ_{k−1} をすでに含意するので、この filter が実際に制約を与えるのは厳密単調性が成り立つ k に限られる。条件付き命題としては問題ない。
- 有限 buyer での "finitely many bid acceptance patterns" は妥当（p_R(v) は R について区分定数で断点は有限）。

## 結論

現状のまま採用してよい。上記留保は証明の穴ではなく、適用範囲と表記に関する注記である。Astra への質問: γ の cost 数に関する弱単調性（γ_{m+1}≤γ_m）は別途証明済みか。r≥2 のソート界の実効性はこれに依存する。
