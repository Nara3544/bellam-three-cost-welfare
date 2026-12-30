# 区間演算の端点を整数で照合する

[通常の検証](ARITHMETIC.md) と同じ閉区間を使い、四則や平方根の戻り値が正しい側の端点であることを、各演算の時点で整数として検査する。これは [MPFR による再計算](mpverify.py) と異なる検算である。

## 1　正確な比較

[dyadic.hpp](dyadic.hpp) の Parts は有限な binary64 を
\[
 (-1)^\sigma n\,2^e,\qquad 0\le n<2^{53}
\]
に分解する。指数欄を \(j\) とすると \(e=\max(1,j)-1075\) である。\(j=0\) なら仮数部だけを用い、そうでなければ \(2^{52}\) を加える。指数欄が2047なら停止する。正負のゼロの比較は等しいとする。

**積。** 二つの仮数部の積は106ビット以内、指数は和である。符号とゼロを処理した後、二つの非負の整数と指数 \((X,e),(Y,f)\) を比較する。例えば \(e\le f\) なら \(X\) を \(f-e\) 桁右にずらして \(Y\) と比較し、等しい場合だけ捨てた部分が非零か調べる。右にずらす桁数が整数型の幅以上なら商は0であり、実際にシフト命令を使わない。等しい場合の逆シフト結果は元の整数以下なので桁あふれしない。

**和。** 指数の大きい項を \(x\)、小さい項を \(y\)、差を \(k=e_x-e_y\) とする。\(k\le70\) なら符号付き整数の和を指数 \(e_y\) で作る。絶対値は \(2^{123}+2^{53}<2^{124}\) で抑えられる。\(k>70\) なら \(x\) は正規化数で、\(|y|<2^{e_x-17}\) である。\(x\) とこれと異なる二進64ビット数の距離は \(2^{e_x-1}\) 以上ある。従って \(x+y\) と候補端点 \(z\) の大小は \(x\ne z\) なら \(x,z\) の比較だけでよく、等しい場合は \(y\) の符号で決まる。減算は符号反転後の和とする。

**商・平方根。** 正の分母 \(b\) に対する \(a/b\) の検証は、端点と \(b\) の積を \(a\) と比較する。平方根は候補の非負性を確かめた上で二乗を比較する。根号の下限が0以下のときは下限0を使う。また、対数で必要な \(x=f\,2^k,\ 3/4\le f<3/2\) も整数で検査する。

## 2　適用範囲

[dyadic.py](dyadic.py) は一時領域のコピーで [interval.hpp](interval.hpp) の区間演算と、[gates.hpp](gates.hpp) および [mesh.hpp](mesh.hpp) の外向きに丸めた単独の四則を差し替える。[dykernel.inc](dykernel.inc) は積の両端を符号による場合分けで初めから選び、それらの**厳密な積**との大小を検査する。同符号・異符号がそれぞれ混在する場合は必要な両方を比較する。他の関数や区間判定本体を変えない。通常の計算で使う四隅を最近接に丸めてからの最大最小とは別の実装である。再計算したテキストログは処理系情報を除き、通常版とバイト単位で一致することも要求する。

この検査で、基本演算における丸めが誤った側に出たために区間が真の値を落とす可能性を、実行した経路について直接調べられる。一方、浮動小数点数のビット配置、整数演算・比較・コンパイラの正しさ、定数と端点の選び方、解析的な剰余と包の式、通常精度の提案値の使い方は依然として確認を要する。定数を使う理由は [ARITHMETIC.md](ARITHMETIC.md) に記した。特に検査回数は独立な数学的命題の個数ではない。

## 3　再現

通常版の同じログを先に作る。整数128ビットを扱える C++20 処理系を使う。

    ./run.sh
    ./stability.sh
    ./shape.sh
    python3 -B dyadic_test.py
    python3 -B dyadic.py run stability shape

[整数の比較器のテスト](dyadic_test.py) は、ゼロ、最小の正の数、正規化数との境界、1と2の前後、最大の有限数、符号、指数差70の前後などを入れ、Python の分数と比較する。[結果](logs/dyadic_test.txt) は和と積の比較45,952組、区間の包含87,132件である。全経路の再実行は [主定理](logs/dyadic/run.txt)、[曲率下限](logs/dyadic/stability.txt)、[費用間隔](logs/dyadic/shape.txt) に分かれる。値表の固定小数点演算、展開係数の多倍長演算は対象外である。

追加の四経路も同様である。上の三経路に加えて次を実行する。

    ./station.sh
    ./global.sh
    ./small.sh
    ./continuum.sh
    python3 -B dyadic.py station global small continuum

記録は [低いオッズ](logs/dyadic/station.txt)、[全停留点](logs/dyadic/global.txt)、[小さい段数](logs/dyadic/small.txt)、[連続の停留点](logs/dyadic/continuum.txt) にある。後述の分も含む十五経路の回数と照合対象は [全体集計](logs/audit.txt) の末尾で確認できる。

[別の二階変分](defects/PROOF.md) は次の独立した第八の実行で検査する。[記録](logs/dyadic/defects.txt) では生成した係数、照合用の有理数テスト、二つの判定、集計の五つのログを比較する。局在化の処理には重複がある。

    ./defects.sh
    python3 -B dyadic.py defects

[細かい階段の比較](logs/dyadic/fine.txt) では [共通変数の半径](fine/linear.hpp) の和も置き換える。[有限例](logs/dyadic/example.txt) は、上記と同じ端点検査に加え、[Python の整数版](finite-example/integer.py) でも独立に計算できる。

    ./fine.sh
    ./example.sh
    python3 -B dyadic.py fine example

[定理32](single/PROOF.md) の試験上界は有理数と整数で直接検査する。無効な正費用を除く [五変数の検査](logs/dyadic/single.txt) と、局在化・正値性の [二範囲の検査](logs/dyadic/sweep.txt) では次を使う。他の共通の経済側・初期領域・順序の記録は run と station に含まれる。

    ./together.sh
    python3 -B dyadic.py single sweep

[定理40の補正](logs/dyadic/tilt.txt) と定理41の [接尾の比較](logs/dyadic/wide_shape.txt)、[末尾2段](logs/dyadic/wide_pair.txt) は、各 [通常計算](tilt/VERIFY.md) と [通常計算の二つの実行](wide/PROOF.md) を終えた後で検査できる。四変数の一次式の半径における三つの和も端点比較の対象に加える。

    python3 -B tilt/run.py dyadic
    python3 -B wide/shape.py dyadic
    python3 -B wide/pair.py dyadic

[定理48の自由な端点](endpoint/PROOF.md) の [端点の整数検査](logs/dyadic/endpoint_prove.txt) にも同じ四変数の一次式を用いた。実行は通常の行列検査の後に行う。

    python3 -B endpoint/run.py dyadic


[定理53の費用の置き換え](packing/REPLACE.md) の [33,857,656,869件の端点検査](logs/dyadic/packing_replace.txt) は、通常の検査と有理数の補助検算の後で実行できる。

    python3 -B packing/run.py dyadic
