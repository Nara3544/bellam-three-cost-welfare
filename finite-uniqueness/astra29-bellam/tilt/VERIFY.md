# 定理40の数値部分

[有限から無制限への追加証明](PROOF.md) の検査である。[一括証明の抜粋 ZIP](../single/KIT.md) には収録しない。通常の主定理は補正の検査を必要としない。

## 1　再現

astra29-bellam の直下で実行する。通常の [実行方法](../README.md) と同じ C++20、binary64、Python 3.9 以降の標準ライブラリを使う。通常側の14区分の [活性化の検査](../logs/active.txt) と [極限の検査](../logs/limit.txt) はそれぞれ ./run.sh と ./stability.sh に含まれる。

    python3 -B tilt/contact.py >logs/tilt_contact.txt
    python3 -B tilt/motion.py >logs/tilt_motion.txt
    python3 -B tilt/run.py
    python3 -B tilt/check.py >logs/tilt_check.txt

次の4行は、MPFR と GMP および別コンパイラでの再検査、二進有理数の端点の検算、サニタイザでの再実行である。MP_CXX と MP_FLAGS の指定は [通常の MPFR 検査](../mpverify.py) と同じ。dyadic と san は通常版との一致を調べるため、通常版の後に実行する。

    python3 -B tilt/run.py mp
    python3 -B tilt/check.py logs/mp >logs/mp/tilt_check.txt
    python3 -B tilt/run.py dyadic
    python3 -B tilt/run.py san

## 2　コードと不等式

* [試験上限](trial.cpp) は [元の例](../witness.hpp) のオッズに直接 \((1-\varepsilon)/(1+\varepsilon)\) を掛けるのではなく、1を足してから掛け、1を引く。全14件で \(T_K\) の上端が \(-1.9\cdot10^{-5}\) 未満である。[通常版](../logs/tilt_trial.txt) と [別実装](../logs/mp/tilt_trial.txt)。
* [接触](contact.py) は [式 (V8),(V9)](CONTACT.md) と (V1) の最後の定数を有理数で検査する。[結果](../logs/tilt_contact.txt)。対数の下限は \(\log((1+u)/(1-u))\) の5次までの正項を使う。
* [後半](plateau.cpp) は元の [plateau.cpp](../plateau.cpp) と比較できる。変更の解析は [TAIL.md](TAIL.md) に分けた。[通常版](../logs/tilt_plateau.txt) と [別実装](../logs/mp/tilt_plateau.txt) は3区分を合わせて外側2,657,505節点。
* [連続側](continuum.cpp) は (V18) のための検査。[式 (L2)](../LIMIT.md) の \(r>.005,\ A>.2,\ r+A<.98\) を含む箱 \([.0049,1]\times[.19,1]\) を出発点に、\(K_c\le4.0381\) の点を全て含める。\(d/r\) の範囲を記録できればその箱は終了。それ以外は \(r+A\ge.98\) または \(T=1+Q+(1+H_c(r))d-4.0381G_c>0\) で捨てる。後者は [end.hpp](../end.hpp) の第3成分の直接代入または中点と区間導関数による一次の平均値評価で行う。他の残差、停留性、解の近傍への収束仮定は使わない。特殊関数の級数の範囲内でのみ呼び出す。箱を捨てられなければ両端込みで二分する。最終的に \(K\) には (V15)、\(\widehat d/d\) には \(1\pm\varepsilon\) を使い、全生存箱の \(n(s)\) を一括して囲う。[通常版](../logs/tilt_continuum.txt)、[別実装](../logs/mp/tilt_continuum.txt) とも \(.0581<n(s)<.8379\) を得た。
* [有理数での別計算](motion.py) は累積分布関数を明示し、絶対差の積分から \(W_1\) を計算する。[3種類の変分960件、両符号の補正1,920件、部分縮小320件](../logs/tilt_motion.txt) を確認した。これは全ての移動についての解析の補助である。

## 3　検査の独立性

[記録の照合](check.py) は帯の端、試験値の符号、二分木の節点と葉、連続側の部分集合の範囲を再確認する。[通常](../logs/tilt_check.txt) と [MPFR](../logs/mp/tilt_check.txt) の両方に使う。[整数演算による照合](../logs/dyadic/tilt.txt) では 45,267,975,122 回の端点等の検査を行い、通常実行の3ファイルとバイト単位で一致した。[ASan と UBSan](../logs/tilt_san.txt) でも同じ3ファイルが得られた。これらの再実行は数学的な除外条件と枝分けの実装を共有する。解析の誤りまで除く形式検証ではない。

