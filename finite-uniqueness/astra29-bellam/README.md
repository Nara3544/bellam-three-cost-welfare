# Bellam 相対取引モデルの有限支持問題

**主結果**　売り手の費用が高々 \(k\) 点なら、全ての有限整数 \(k\ge8\) で最悪の売り手・買い手の分布対は共通の正の尺度を除いて一意である。さらに同じ結論を \(2\le k\le7\) でも導いた。売り手は費用0を含むちょうど \(k\) 点、買い手はちょうど \(1+2^{k-2}\) 点を使う。初めから買い手の支持点数には制限を置かない。\(k=1\) は効率的で一意性がない。

**\(k\ge8\) の一括証明を読むには [定理32](single/PROOF.md) から始める。** 全段数に一つの [試験階段](single/TRIAL.md) を使い、[定理31の表](sweep/PROOF.md) に段数の逆数を二つの区間で入れる。あとは停留式を外して、表が定める凸領域で両端と全ての幅を動かす二次形式を評価する。\(13\le k\le4000\) を含め、個々の \(k\) の最小化や行列検査を必要としない。再現は ./together.sh、[判定](logs/together.txt) と [別処理系](logs/mp/together.txt) を参照。

独立した [一括証明の抜粋 ZIP](bellam-k8.zip) には本文・ソース・照合用ログが入っている。[再現案内](single/KIT.md)、[49ファイルからの再計算](logs/kit.txt)、[ZIP を展開した後の主検査と補助検査](logs/kit_verify.txt) を用意した。

本稿は**計算機援用証明案**である。局在化、階段の形状、二端点も含む解の一意性、一般の分布対の等号分類を区別した。外部査読と証明支援系による形式検証は未了。まず [読み方と依存関係](GUIDE.md)、[主定理](PROOF.md)、[証明と検査の対応表](REVIEW.md)、[監査記録](AUDIT.md) を参照されたい。保存した検証記録の横断照合は [全体の集計](logs/audit.txt) にある。

前提は、非負・独立・有限平均、最善厚生の期待値が正、売り手は同値で受け入れ、買い手の同利潤では受諾確率最小を選び最大利潤0では不参加、留保価格は分布対に応じて最適化するというもの。[モデルの定義](TRANSFER.md) §1 と [主定理・証明案内](PROOF.md) から読める。

## 1　証明の選び方

[一括証明](single/PROOF.md) は、全ての \(m=k-1\ge7\) に対して \(K_m<(101+89/m)/25\) を示すところから始まる。\(T_K=G(\mathcal K-K)\) とおくと、[定理31](sweep/PROOF.md) に明記した二つの領域で、全ての非零変分について
\[
       T_K''>\dot r^2+\dot Q^2+\sum_i\dot a_i^2 .
\]
正値性を判定する際に停留点であることを使わない。これにより全ての最小点を一つに絞れる。正値性の [1,575箱の被覆](sweep/REPLAY.md) は、有理数の体積公式と各箱の直接の再検査でも確認した。

### 段数によって行列を使い分ける証明

以下は [定理1–3](PROOF.md) の証明である。

1. [経済側の帰着](TRANSFER.md) は達成と等号条件を扱う。新しい [活性化](ACTIVATION.md)、[接触](CONTACT.md)、[等利潤](PLATEAU.md) の検査を使う。任意の買い手の一意性を質量の等式で示す。
2. [階段の達成](BASE.md)、[最初の順序違反の排除](ORDER.md)、[相対幅の順序](RATIO.md)、[端点と値による絞込み](SCALAR.md) により、全ての最小点を包含する。[幅の一様評価](WIDTH.md) では \(1/5<ma_i<4/5\) が成り立つ。ここで \(m=k-1\)。
3. 真の最小オッズ \(K\) を固定し、目的関数との差に正の係数を掛けた \(\Phi_K\) を使う。二つの最小点を結ぶ線分で [二階変分](VARIATION.md) の正性を証明する。端点も幅も動かせる。もし相異なる二点があれば中点で値が負となり、大域的な非負性に反する。

| 費用の点数 | 方法 | 検査 |
|---|---|---|
| \(8\le k\le192\) | [有限側](FINITE.md) で全候補の一次量を一つの包に集め、線分上の区間行列の制約空間での正性を検証 | [全185件](logs/finite.txt) |
| \(k\ge193\) | [一括側](TAIL.md) で段数に依存する和を解析的に抑え、最後の三変数の正定値を判定 | [段数に共通の30小箱](logs/uniform.txt) |

以前に未解決とされた13〜4,000点のうち、13〜192点は上段、193〜4,000点は下段に入る。4,001点以上も同じ下段で扱う。先の個別証明や「十分大きい」の開始点、数表を入力にしない。

曲率には [別証明の定理25](defects/PROOF.md) も用意した。根を正確に残し、非根だけを多項式にした別の目的関数で全範囲を再検査した。[区間行列による185件](logs/defects_finite.txt) と [一括側の64箱](logs/defects_uniform.txt) が通る。局在化と経済側の等号分類は共通である。

## 2　追加結果

* [定理12](STATIONARY.md) と [定理13](global/PROOF.md) は、全ての \(m\ge1\) で、階段族の開領域内の**停留点そのものが一つ**であることを示す。オッズにも順序にも条件を付けない。全域での狭義凸性は主張しない。
* [定理14](small/PROOF.md) は経済側の帰着を \(k=2\) まで広げる。[定理15](small/VALUES.md) は低い段数の解を [小数50桁の区間](small/coordinates.csv) で検証し、下記の階差、上下界、交互に並ぶ費用の結果を全 \(k\ge2\) に延ばす。
* [定理16](global/DESCENT.md) は、任意の位置への段の挿入で得られる一次改善と、どこからでも収束する勾配法を与える。[定理17](global/GRADIENT.md) は幅0を含む領域での勾配不等式の最良定数が \(m^{-2}\) の桁であることを示す。
* [定理18](TIES.md) は、同利潤での選択を変えたときにも下限が保たれること、達成の必要十分条件、最悪対での厚生の変化を与える。
* [定理19](LOCAL.md) は、固定売り手への応答の安定性を \(k\ge3\) に拡張する。費用2点では全売り手の最悪買い手を明示し、近さの評価に平方根が必要な例を与える。
* [費用間隔](BEND.md) と [モーメントの伝播](FLOW.md) は、最初の入札切替点から測った間隔の狭義凹性を全 \(k\ge8\) で示す。
* [階段の安定性](STABILITY.md) と [連続極限](LIMIT.md) は、幅の順序を仮定しない階段族全域で、最小点からの二乗距離で保証の差を上下から抑える。定数は \(k\) に依存しない。
* [等利潤から離れる方向](TRANSVERSE.md)、[固定売り手への応答](RESPONSE.md)、[分布対の安定性](PAIR-STABILITY.md) は、固定 \(k\ge3\) の下、保証の差 \(e\) に対する一次ワッサースタイン距離 \(O_k(\sqrt e)\) と同じ費用質量の階段までの距離 \(O_k(e)\) を与える。
* [保証値の検証](VALUES.md) と [十進区間表](values.csv) は \(8\le k\le4001\) の3,994件を収録する。例えば \(k=13\) の厚生比は \([.8125532257899914929109298,.8125532257899914929109299]\) に入る。
* [方程式と計算量](ALGORITHM.md) は、解の代数性と、段数 \(m\) に対し \(m\,\mathrm{poly}(p+\log m)\) ビット演算で \(2^{-p}\) 精度の解を得る方法を示す。買い手は木の生成規則で表す。
* [階差の定理](differences/PROOF.md) は、段数によらない11次の近似式を [係数方程式](differences/FORMAL.md) から構成し、[余項](differences/ERROR.md) を明示する。厚生比とオッズは、全 \(k\ge8\) で1〜6階の階差が厳密に交代する。[鋭い上下界](differences/RATES.md) には最良のシフト定数も記した。
* [隣り合う支持点数の比較](INTERLACE.md) は、最高の買い手価値を1としたとき、最悪売り手の正費用が交互に並ぶこと、各順位の質量と幅が小さくなることを示す。
* [定理20](law/PROOF.md) は各費用区間で、両方の累積分布がそれぞれ連続極限の累積分布と一度だけ交わることを示す。[輸送距離](law/DISTANCE.md) の主項は最高価値を1にしたとき売り手で \(0.06376726719/m\)、買い手で \(0.15137142325/m\) である。
* [定理21](law/RESPONSE.md) は、最悪売り手を固定した場合の買い手の安定性定数を全ての \(k\ge3\) と連続極限に共通に取る。[定理22](law/SUPPORT.md) は買い手の点数 \(n\) を制限したときの差に対し、木の深さ \(j\) による両側評価 \(e^{O(j)}/(n(j!)^3)\) を与える。
* [定理23](law/MODULUS.md) は、階段対の分布について全段数共通の安定性の最良指数が \(1/3\) であることを示す。定理6で \(k\) を固定した場合の指数 \(1/2\) とは区別する。
* [定理24](law/GRID.md) では価値の位置を先に選び、確率についての厳密な最適性検査を行う。[13点の具体的な有限小数の対](pair13/reduced/README.md) と [2,049通りの格子](pair13/reduced/bounds.csv) も収録した。
* [定理25](defects/PROOF.md) は、最小点でのオッズの二階微分について、両端と各幅の変分の二乗和に対する一様な下限を \(3/2\) から \(3\) に改善する。
* [定理26](contraction/PROOF.md) は、全ての点数で再帰の行の二階以上の導関数が負であることを示す。根以外の展開次数を一つ上げると、オッズの誤差は費用8点以上で .110317 倍以下になる。[最良定数と極限](contraction/RATE.md)、[木を列挙しない13点の計算例](contraction/EXAMPLE.md) を付した。
* [定理27](residual/PROOF.md) は先行の [節点対の仮定 (H)](../noon25-residual/PROOF.md) を証明する。さらに [定理28](residual/DEPTH.md) は、深さ \(n\) 以降の木を打ち切った二階微分の誤差について、点数を動かしたときの上限の対数を \(O(\log n)\) の誤差で求める。深さ23まで残せば一様に \(2\cdot10^{-12}\) 以下である。ノルムは定理27 (N3) による。
* [定理29](fine/PROOF.md) は、最大対数幅が0に近づくとき、先行資料の領域全体で主要部の正定値と残差の片側相対上限を証明する。最小限必要な比率の極限は **8.774244% 超、8.8% 未満**。粗い幅を残す場合の上限は主張しない。
* [定理30](finite-example/PROOF.md) は、有限の \(m\ge614\) で8%、\(m\ge13\) で \(1/30\) の相対上限を反証する。[整数だけでの証明書](logs/example_integer.txt) と [具体的な幅・方向](finite-example/cases.txt) がある。
* [定理33](uniform-law/PROOF.md) は階段に限らず任意の売り手・買い手について、費用の点数に共通の最良の安定性指数が \(1/3\) であることを示す。[定理34](uniform-law/INFINITE.md) では両側の点数を制限しないときの指数 \(1/2\) を示す。
* [定理35](uniform-law/SUPPORT.md)、[定理36](quantization/PROOF.md) は価値を高々 \(n\) 点にした場合の保証値の上昇を扱う。全ての \(m,n\) で、売り手も選び直す場合を含め、通常の木の各点を下向きに移して \(n\) 点にする最小輸送費と共通の定数倍以内で一致する。
* [定理37](quantization/LAST.md) は \(n=2^{m-1}\) のときの増分に対し、偶奇の差を含む漸近同値を与える。[定理38](quantization/EXACT.md) はこの制約で十分大きい全ての \(m\) に対しても最悪対を一意に決める。[定理39](quantization/SAVING.md) は売り手を選び直すことによる改善の初項と最適階段の変位を求める。
* [定理40](tilt/PROOF.md) は、有限の \(k\ge8\) と無制限の場合に、売り手の法則の距離に \(10^{-7}\) を掛けた分まで含めて比較する階段・連続対を与える。[無制限での全等号対](tilt/LIMIT.md) を有限側の比較から同定する。これを定理33の全体版と定理34–39で使える。主定理と一括証明はこの追加結果を前提としない。
* [定理41](wide/PROOF.md) は、先行資料の広い領域で、三番目に大きい幅が十分小さければ全ての方向で曲率の下限を与える。末尾の幅を固定したまま、細かい先頭部分の形だけを動かす場合は、粗い幅の数を制限しない。
* [定理42](stieltjes/PROOF.md) は、階段の幅を固定すると、重みと利得が正測度のスティルチェス変換で表せることを示す。[順序によらない条件](stieltjes/ORDERLESS.md) の下で、\(r>0\) 上の共通座標で狭義凸性が得られ、オッズの最適な左端が一つに決まる。
* [定理43](stieltjes/COMPARISON.md) は、\(A\le1\) または \(L\le1.1\) なら、総幅を保った連続化との重みの差が \(r\) に関して完全単調になることを示す。利得については [追加条件の下での一階の比較と二階での反例](stieltjes/GAIN.md) がある。
* [定理44–45](stieltjes/POSITIVE.md) は、重みの差の完全単調性と利得の差の狭義減少を、幅の並び順や長さの制限なしで示す。[定理46](stieltjes/THRESHOLD.md) は、利得の差の各階微分について、全ての階段で符号がそろう左端の範囲を厳密に決める。
* [定理47](stieltjes/GLOBAL.md) は、幅の条件を全て外して定理42と同じ左端の一意性を証明する。最小値や停留性の仮定はなく、任意の幅列を固定したときのオッズの大域的な臨界点は一つである。
* [定理48](endpoint/PROOF.md) は広い領域で末尾の個数を制限せず、左端と先頭の細かい幅を同時に動かす。固定した末尾に任意の連続長を前置した場合には、対数左端とその長さの二階微分に二乗和の \(1/4\) の下限がある。
* [定理49](stieltjes/CUTOFF.md) は、極の係数比が連続解以下になる位置の正確な範囲を与える。境目は \(2(1-e^{-X})=X\) の正の解である。これにより定理48で固定する末尾の順序も自由になる。
* [定理50](packing/PROOF.md) は、利得による得点関数を外から固定した問題で、正の費用の活性化と等利潤を全点数に対して解析的に示す。[定理51](packing/LIMIT.md) は価値の混合を含む鋭い上限、[定理52](packing/RATE.md) は有限点の損失の一次係数を与える。
* [定理53](packing/REPLACE.md) は定理51を元の得点再帰に使い、全ての \(k\ge8\) で無効な正費用を別の一つか二つの費用で置き換えて排除する。[低い費用の部分縮小](COLLAPSE.md) に依存しない活性化の証明である。
* [定理54](control/PROOF.md)、[定理55](control/GENERAL.md) は点数制限のない保証値と最悪対の一意性を、有限点への近似を経ずに直接示す。[式 (C47)](control/GENERAL.md) は売り手の分布だけから各価値に保証を与える留保法則である。[144桁の上下界](logs/control_block.txt) を含む数値判定には Python 標準の整数・有理数だけを使う。[別冊 ZIP](bellam-continuous.zip) と [展開後の再検証](logs/control_zip.txt) もある。
* [定理56–57](chain/PROOF.md) は、先行の広い領域全体で主要部の二階微分を分解し、二つの段にまたがる核の重み付きノルムを (11/2) 未満に抑える。これを用いると、正定値性の十分条件は各段の間で5次の行列を保持して判定できる。全ての幅列について十分条件を示したわけではない。
* [定理58](subspace/PROOF.md) と [定理59](terminal/PROOF.md) は、同じ広い領域で任意の幅列・全段数に共通な主要部の二階微分の下界を示す。右端と総量が一次で一定の全方向を扱い、対数座標で重複を含めて (4761/320000) 以下の固有値が高々2個と分かる。留保価格の最適化や残差の評価とは区別する。

## 3　再現手順

このディレクトリで実行する。通常の計算には C++20 コンパイラ、IEEE 754 binary64、Python 3.9 以降の標準ライブラリ、POSIX シェルを使う。値表には符号付き128ビット整数を扱えるコンパイラが必要。確認した [環境](logs/machine.txt) は arm64 の Apple clang 21.0.0 と Python 3.9.6。シェルから CXX と PYTHON を指定できる。Python の最適化オプションで assert を外さないこと。

### \(k\ge8\) の一括証明

    ./together.sh
    python3 -B clean.py --together --compare

1行目だけで [定理32](single/PROOF.md) の計算機援用部分を全て行う。2行目は記録や試験座標のない作業フォルダを作り、同じ計算をやり直して [ログを照合](logs/together_clean.txt) する。初めから同じ環境とバイト単位で一致することを求めない場合、--compare を外せる。

    ./single_sanity.sh
    ./sweep_sanity.sh
    python3 -B sweep/total.py
    python3 -B sweep/volume.py logs
    ./sweep_replay.sh

これらは任意の [再検査](sweep/REPLAY.md)。順に [比較例と無効な費用](logs/single_sanity.txt)、[局所式と木](logs/sweep_sanity.txt)、[有理数での二階変分](logs/sweep_total.txt)、[被覆の体積](logs/sweep_volume.txt)、[探索を使わない曲率再計算](logs/sweep_replay.txt) を扱う。手元の直接再計算は約3分半。各式とプログラムの対応は [定理32 §5](single/PROOF.md) にある。

### 定理1–3の行列による証明

    ./run.sh

主定理に必要なプログラムを再ビルドし、最後が「PASS contiguous support coverage k=8..192 and k>=193」となれば全範囲を検査済み。[集計](logs/check.txt)、[算術の前提](ARITHMETIC.md)、[監査記録](AUDIT.md) を参照。手元では約10分。再現時はログを作り直す。古いログを保持したい場合はこのフォルダの複製で実行する。全スクリプトとも一時生成物は scratch 以下に置く。

表と記録を持たない作業フォルダで検査するには [ソースのみからの再ビルド](clean.py) が使える。通常の ./run.sh も過去の判定結果を入力にはしない。最初のコマンドは主定理だけ、二つ目は低い点数と全停留点も含む。最後の --compare は同じ環境で元の保存記録とのバイト単位の一致も求める場合の指定である。

    python3 -B clean.py --main-only
    python3 -B clean.py --compare

同じ環境で [ソースのみから再計算した結果](logs/clean.txt) は、主定理、全停留点、低い点数について26個の記録がバイト単位で一致した。

### 全停留点、低い段数と勾配法

    ./station.sh
    ./global.sh
    ./small.sh

これは [低いオッズ](logs/station_check.txt)、[高いオッズと小次元](logs/global_check.txt)、[経済側の低い段数](logs/small_check.txt) の順である。主定理の範囲だけなら run.sh で完了する。

### 別証明による二階変分

    ./defects.sh
    ./defects_sanity.sh --response
    python3 -B clean.py --alternate --compare

上から [曲率の判定](logs/defects_check.txt)、[補助測度の回帰テスト](logs/defects_response.txt)、[ソースだけで再現した記録](logs/defects_clean.txt)。別証明でも最初に [低いオッズの領域](STATIONARY.md) を使う。この検査の前提は上の ./station.sh と共通である。

### 費用13点の復元

    ./pair13.sh

[売り手13点](pair13/seller.csv) と [買い手2,049点](pair13/buyer.csv) の全確率と支持を囲い直す。整数区間の縮小と [全ての親子の釣合い](logs/pair13_check.txt) を確認する。[出力の読み方](pair13/README.md) を参照。

[有限小数で固定した例](pair13/reduced/README.md) は次で全留保を有理数で検査できる。2行目は位置の選択と確率の再最適化も行う。

    python3 -B law/standalone.py
    ./reduced.sh

### 追加結果と検算

    ./shape.sh
    ./stability.sh
    ./values.sh
    ./experiments.sh
    ./continuum.sh
    ./supplement.sh
    python3 -B audit.py

順に [費用間隔](logs/bend_check.txt)、[一様な曲率下限と連続問題](logs/stability_check.txt)、[保証値表と階差](logs/values_check.txt)、[片側微分と応答](logs/tangent.txt) および [射影](logs/projection.txt)、[連続の全停留点](logs/continuum.txt)、[挿入と降下](logs/descent.txt)、[動く測度](logs/transport.txt)、[同利潤での選択](logs/ties.txt)、[小さい段数の応答](logs/local.txt) を扱う。supplement.sh は同梱の [小段数の座標表](small/coordinates.csv) を使う。この表も作り直す場合は次節の refine.sh の後で行う。値の証明は stability.sh の曲率下限を使用する。audit.py は保存ログとCSVを確認するだけで、箱の再計算はしない。

### 高次展開と隣接する解の比較

    ./differences.sh
    ./interlace.sh
    ./refine.sh
    ./law.sh
    ./contraction.sh
    python3 -B residual/cap.py >logs/residual_cap.txt
    python3 -B residual/check.py >logs/residual_check.txt
    ./fine.sh
    ./fine_sanity.sh
    ./example.sh
    python3 -B finite-example/integer.py >logs/example_integer.txt
    python3 -B audit.py --extended

この部分の高次展開には MPFR と GMP も使う。必要に応じて MP_FLAGS でヘッダとライブラリの場所を指定する。[11次までの係数と誤差](logs/differences.txt)、[上下界の判定](logs/rates.txt)、[費用の比較](logs/interlace.txt)、[小さい段数での橋渡し](logs/small_compare.txt)、[連続極限との交点と距離](logs/law_check.txt)、[最良の縮小率の段数比較](logs/contraction_spectrum.txt) を再計算する。残差の検査では [極限定数](logs/residual_cap.txt)、[深さと節点の微分式](logs/residual_check.txt) を確認する。[細かい階段の全区間](logs/fine_check.txt) と [微分方程式による検算](logs/fine_identity.txt)、[有限の7例](logs/example.txt) と [整数による別計算](logs/example_integer.txt) も含める。最後のコマンドは保存済みの微分上限から十進数と分数で計算する部分と、小さい木の座標・比較・挿入・微分、同利潤の処理と2点の明示解、13点の表の検算をやり直す。

### 分布の安定性と買い手の点数の制約

    ./quantize.sh
    ./quantize.sh --mp

[連続の一次係数と費用順位](uniform-law/VERIFY.md)、[買い手の点を減らすときの計算](quantization/VERIFY.md)、[統合後の重みと微分](quantization/BALANCE.md) を参照。1行目では保存済みの [通常の極限](logs/limit.txt) と [別実装の極限](logs/mp/limit.txt) を定数の入力とする。2行目は先頭係数と有限の18例を別の設定でも計算し、[11項と72区間の照合](logs/mp/quant_check.txt) を行う。

### 無制限での等号分類と距離付きの比較

    python3 -B tilt/contact.py >logs/tilt_contact.txt
    python3 -B tilt/motion.py >logs/tilt_motion.txt
    python3 -B tilt/run.py
    python3 -B tilt/check.py >logs/tilt_check.txt

[定理40](tilt/PROOF.md) の比較問題には [別処理系・端点の整数演算・サニタイザ](tilt/VERIFY.md) も用意した。

### 粗い幅を残した曲率と、幅を固定した比較

[定理41](wide/PROOF.md)、[定理42–47](stieltjes/PROOF.md)、[定理48](endpoint/PROOF.md) には次の別検査がある。

    python3 -B wide/direct.py
    python3 -B wide/identity.py
    python3 -B wide/shape.py
    python3 -B wide/pair.py
    python3 -B wide/check.py
    python3 -B stieltjes/check.py
    python3 -B stieltjes/joint.py
    python3 -B stieltjes/gain.py
    python3 -B stieltjes/convex.py
    python3 -B stieltjes/order.py
    python3 -B stieltjes/cross.py
    python3 -B stieltjes/extra.py
    python3 -B stieltjes/cutoff.py
    python3 -B endpoint/paths.py
    python3 -B endpoint/run.py
    python3 -B endpoint/check.py

### 得点を固定した問題と、費用の置き換え

[定理50–53](packing/PROOF.md) の [検査と再現](packing/BOX.md) では次を使う。別処理系、端点を整数で照合する検査、サニタイザは run.py の末尾にそれぞれ mp、dyadic、san を付ける。

    python3 -B packing/check.py
    python3 -B packing/run.py

### 点数制限のない場合の直接証明

[定理55](control/GENERAL.md) の全数値判定は最初の3行。[非増加の利潤を仮定した定理54](control/PROOF.md) の独立な検査と [補助検算](control/TEST.md) は残りの4行。最後の行で [別冊](bellam-continuous.zip) の内容と上の全記録も照合できる。

    python3 -B control/block.py
    python3 -B control/augmented.py
    python3 -B control/prefix.py
    python3 -B control/interval.py
    python3 -B control/check.py
    python3 -B control/variation.py
    python3 -B control/arithmetic.py
    python3 -B control/archive.py --replay

[定理56–57](chain/PROOF.md) は次を使う。run.py は mp、san、dyadic の引数にも対応する。

    python3 -B chain/test.py
    python3 -B chain/run.py
    python3 -B chain/check.py

[定理58の方法](subspace/VERIFY.md) と [定理59の検査](terminal/PROOF.md) は上記の核の検査に続けて実行する。個々の支持点数には依存しない。どちらの run.py でも、mp、dyadic、san を -j の前に指定すると補助検査を行う。

    python3 -B subspace/run.py -j 3
    python3 -B subspace/check.py
    python3 -B terminal/run.py -j 3
    python3 -B terminal/check.py
    python3 -B terminal/test.py

### 任意の別処理系・実装検査

    python3 -B mpverify.py
    python3 -B mpverify.py --shape
    python3 -B mpverify.py --stability
    python3 -B mpverify.py --values
    python3 -B mpverify.py --interlace
    python3 -B mpverify.py --station
    python3 -B mpverify.py --global
    python3 -B mpverify.py --small
    python3 -B mpverify.py --continuum
    python3 -B mpverify.py --defects-uniform
    python3 -B mpverify.py --defects-finite
    python3 -B defects/check.py logs/mp >logs/mp/defects_check.txt
    ./differences.sh --mp
    ./law.sh --mp
    python3 -B mpverify.py --spectrum
    python3 -B mpverify.py --fine
    python3 -B mpverify.py --example
    python3 -B mpverify.py --single
    python3 -B mpverify.py --sweep
    python3 -B single/check.py logs/mp --all >logs/mp/together.txt
    python3 -B sweep/volume.py logs/mp >logs/mp/sweep_volume.txt
    python3 -B contraction/limit.py logs/mp >logs/mp/contraction_limit.txt
    python3 -B contraction/check.py logs/mp >logs/mp/contraction_check.txt
    python3 -B dyadic_test.py
    python3 -B dyadic.py run stability shape station global small continuum defects fine example single sweep
    python3 -B audit.py --mp --extended --dyadic
    ./sanity.sh
    ./sanity_extra.sh
    ./defects_sanity.sh

[別処理系](logs/mp/machine.txt) は GNU C++ 16.2.0、MPFR 4.2.2、GMP 6.3.0。必要に応じ MP_CXX と MP_FLAGS でコンパイラとヘッダ・ライブラリの検索パスを指定する。再実行では [別の検証記録](logs/mp) を上書きする。[整数による端点の照合](DYADIC.md) は通常版の処理系で実行し、検査した演算回数を [別フォルダ](logs/dyadic) に記録する。最後の三つは Clang のサニタイザを使う抜取検査。[対照実験](ECONOMIC-INPUT.md) は同じ親ディレクトリの先行資料を読み直す任意の追加検査で、主定理と追加結果の再現には不要である。

## 4　読み方と注意

[監査記録](AUDIT.md) には、以前の資料との関係、変更した計算、照合の限界を記した。処理系を変えた再計算も導出を共有している。複数の部分結果が同じ仮定から出る場合、それらの数値の一致だけで仮定が証明されるわけではない。なお「最小点が一つ」と「全域で狭義凸」は異なる。後者をこの論証から結論していない。
