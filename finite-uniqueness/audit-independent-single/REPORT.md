# 階段族の独立監査

対象は astra29-bellam の階段族。行番号は同ディレクトリ基準。一般分布の等号分類・支持点数・経済的解釈は対象外。src は既存 logs、scratch、.git を除いた作業用コピー。src/logs は新規実行分。src/saved は再生用の既存の葉データ。

## 所見と重大度

- 重大・高・中の反例や候補脱落を、確認した範囲では発見しなかった。形式検証ではない。
- 軽微な検査仕様差。global/PROOF.md:94 の観測値はピボット >10.94。global/close.cpp:109–111 と verify_global.py:31 は >8 を要求する。今回の実測最小は 10.9481398384 なので記載と一致する。将来 8〜10.94 でも集計は通る。定理に必要な正性には影響しない。再現は src/logs/global_close.txt の2〜6行と両コードの比較。

## k=2〜7

- k=2、定理13 §2 は成立。global/PROOF.md:13–24 の一段式を元の再帰に代入して確認。固定 a で r+a³/r の唯一の最小は r=a^(3/2)。z=√a で微分の符号は −1+2z²+z³+z⁴+z⁵。0と1で異符号、区間内で狭義増加。
- k=3〜7、定理13の該当部分は計算機援用の範囲で支持。BASE.md:78–94 の分割は C 不変、d が uv 減り、固定 b₀ の利得差が非負なので T は少なくとも uv H_new 減る。最小化列の r→0 は最初の正幅に対応する根の重みが発散して排除され、幅ゼロなら低い段数での達成となり狭義減少に反する。
- global/COMPACT.md:88–96、global/domain.cpp:8–43 の粗い箱から最大幅の先頭・末尾・中間を分け、順序を課した再評価まで323,262節点。global/PROOF.md:42–47 の t<.32 から m=2 の A<.64 は従う。global/close.cpp:6–10,58–115 で m=2〜6 の K は [1,7.5]。K>1 は BASE.md:42–47 と C≥exp(A) から従う。分岐は中点共有、両側再帰、葉と枝の個数照合。生存葉数は順に28、212、470、838、878。locate.hpp:8–21 は全葉から r,K,各幅の包を作る。
- global/direct.hpp:46–112 で F の最終行は T、その微分行は全勾配。固定点包含に使う実行列は任意なので近似逆の誤差で根が落ちない。10回の交差後の直方体で固定 K に対し Hessian(T)−1.5G(I+11ᵀ) を Schur 消去する。符号は ∂K T=−G と一致。大きい K を他端にも使える。src/logs/global_close.txt:2–6 と global.out を参照。

## k≥8 の論理と実装

- single/PROOF.md:18–28,43–52。single/verify.py の差分と t=(1−y/7)x の変換、Bernstein 係数の正の階乗倍率、二分時の共通分母を確認。15条件を整数で再検査した（base.out）。上界最大は 796/175 < 91/20。初期領域 station_domain.cpp:8–43 は順序を前提とせず計21,114節点、order.cpp と ratio.cpp の再実行は393,191、61,013節点。station_base.hpp:5–9 の上端は区間 91/20 の上側。
- sweep/main.cpp:8–34、location.hpp:48–114、band.hpp:54–129、phase.hpp:15–30。p の両範囲は 1/20 を重複して含む。小さい側で p=0 を閉包に含め、scaled.hpp:70–111 では p 下端が正の場合だけ逆算。大きい側は 29p>1 なので同じ時間区画内の連続二段を落とさない。端の時刻を独立に持ち、前後に接続し得る区画を使う。band.hpp の tight は早期集計の分岐で、最終的な表への包含は rectangle.hpp:7–32 が千倍した区間で再検査する。大きい側の K 下端は 4.007+3.6/20=4.187、上端は初期制限、X 上端は X+.2p から従う。
- sweep/PROOF.md:19–47,59–66。固定 p で q>0 なので相対幅条件は一次不等式。X の各二階微分は m/(1−a_i)²>0、下限制約は自明。K の条件は p のみに依存し、大きい K を固定しても線分が残る。T=G(𝒦−K) で高い側の値と勾配はゼロ、低い側は非正。全方向の狭義凸性があれば矛盾。最小点で Hessian(𝒦)=Hessian(T)/G。
- sweep/rectangle.hpp:33–55 から曲率用の箱を作り直し、atlas.hpp:46–74 と pathcover.hpp:60–92 で両側を再帰。path.hpp:29–73 は一歩が区画幅を超えなければ証明を失敗させる。終端到達不能と評価失敗を区別。sweep/causal.hpp:16–60 の3成分は二成分の更新を二乗展開した係数に一致し、5次まで加算した残りは6次項ノルムを 1−d で割っている。
- VARIATION.md:53–82 と sweep/HESSIAN.md:35–56,121–170 を照合。T の終端項 −2εθ_m(0)/Q から ρε の半係数に M_*+b d_r が入る。l=l′+pλ(ε−ρ) により混合半係数はさらに pλ(T_r−T_e)−Ch(pλ)² だけ変化。望遠和では −pF(0)/r と +2pF(A)/Q、幅の局所行列では全3成分から1を引く。energy.hpp:72–79,103–139 と pathbound.hpp:10–45 の両方で一致。τ≤0 と幅非減少から内部の残り (a_i−a_{i+1})τ_i φ_i² は非負。

## 定理31・32の判定

- 定理31(a) を支持。2本の局在化を初期箱から実行し、小さい側394箱、大きい側505箱が残り、全て表への包含を通過した（src/logs/sweep_small_location.txt:1–6、sweep_large_location.txt:1–7）。大きい側の K 上端の表示 4.5500000000000016 は外向き丸め。真の候補は仮定 K≤91/20 と交差できる。
- 定理31(b) を支持。sweep/volume.py:14–75 で表の r,A,K,p の断面積を折点間の高々三次式として有理積分した。613箱と962箱は内部が互いに素で全体積と一致。閉箱の有限和なので凸多面体の境界にも欠落はない。小さい側の交差体積ゼロの9箱も検査した。sweep/replay.cpp:19–78 は表から残りの変数の制約を再構築し、既存の合否や余裕を流用せず全葉の正性を再計算。小さい側823,450局所項で det 最小 .001788736、score 最小 .000193397、大きい側486,843辺で .09293539、.0000217203。いずれも下限1を引いた後の値（again.out:1–4）。この検証が終了した時点で、同じ目的の曲率箱の新規探索は途中で停止した（redundant-search.partial）。再現手順は完走した局在化と全葉再生を記載した。
- 定理31(c)、定理32の階段族に限った結論、主定理1を支持。局在化から凸領域全体の評価へ移る段階で停留条件の再利用を要しない。m≥7 で 91/20 以下の停留点は唯一であり、内点の大域最小点、そこでのヘッセ行列は正定値という推論に破綻を見いださなかった。

## 独立検算と丸め

- independent.py は既存の座標を読まず、終端の重みを逆向きに分配し、T(0),T(1) からオッズを再構成する。74桁 Decimal、刻み 10⁻¹⁷ の中心差分と Newton 法。m=1〜9 で固定 K の勾配残差は最大 9.08×10⁻²⁹ 未満。m=2〜6 は 1.5G(I+11ᵀ) を引いた後の最小ピボット 10.94813983877、m=7〜9 は (I+11ᵀ) を引いて 9.7533 超（independent.out）。一初期値からの探索なので一意性の証明には使わない。
- seam.cpp は両欄共通の m=20、r=.079、K=4.22、U=.30、V=.68、A≈.545895、X≈.159224 を構成。T≈−.00168731 で値の等式を外したまま検査した。ρ=1 で ε が正、ほぼゼロ、負の方向を含む8方向、刻み 10⁻⁴ とその半分で直接再帰の二階差分を右辺で割ると最小 9.80862（seam.out）。exact.py では別に m=1,2,6,7,19,20,21,100 の80例で端点混合補正の望遠和、l の置換、τ 補正の不等号を有理数で検算した。
- compile.sh:6、interval.hpp:24–106。最近接・非正規化数・IEEE 形式の検査と符号別1 ulp 外向き拡張を確認した。exp は |y|≤1/4 で次数15の尾部係数の1からの差 ≤1/63、log は v<.05 で残りの係数 ≤1/(25×.95)。probe.cpp と exact.py で二進値を正確に Decimal に戻し、100桁の exp, ln, sqrt と8,193組照合して包含違反なし（exact.out）。これは処理系全体に対する丸め保証ではない。

## 再現

この報告のディレクトリで実行。元の実行時は src に既存の logs と scratch をコピーしていない。別途 src/saved に元の曲率葉2ファイルのみをコピーしたものを置き、葉の範囲・補助パラメータだけを入力して再判定する。

~~~sh
export TMPDIR="$PWD/src/scratch"
python3 -B independent.py
c++ -std=c++20 -O3 -ffp-contract=off -fno-fast-math probe.cpp -o probe
./probe | python3 -B exact.py
c++ -std=c++20 -O3 -ffp-contract=off seam.cpp -o seam
./seam
cd src
python3 -B single/verify.py single/certificate.json
for f in station_domain order ratio; do ./compile.sh "$f.cpp" -o "scratch/$f" && "scratch/$f"; done
sh global.sh
sh sweep.sh build
for stage in small_location large_location; do scratch/sweep_main "$stage"; done
python3 -B sweep/volume.py saved
./compile.sh -Iscratch/sweepinc sweep/replay.cpp -o scratch/again
python3 -B sweep/replay.py saved scratch/again
~~~

## 未確認点

全ての補題の逐行形式化、全ての区間収縮式の独立再実装、異なるコンパイラや多倍長区間での全探索は行っていない。特に global/aggregate.hpp の全不等式、有限メッシュの全更新、接尾測度のモーメント誤差、接頭曲率の高階微分上界には元の解析・実装への依存が残る。再生と探索は同じ局所評価器を共有する。一般分布への帰着は別担当であり、定理14・32の経済側を含む全体の判定はここでは行わない。
