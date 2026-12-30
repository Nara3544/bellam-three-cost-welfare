# 定理41　粗い幅が残るときの曲率

## 1　主定理との位置付け

[一括証明](../single/PROOF.md) は、全ての最小点を含む凸領域で全方向の曲率を証明した。ここでは、先行資料の [課題 (E)](../../noon25-economics/PROOF.md) にある、最小点から離れた階段も含む広い領域を考える。[定理29](../fine/PROOF.md) は最大幅が十分小さい場合の結果である。以下では二つまで大きな幅が残ってよい。また形状の向きを制限すれば、粗い幅をいくつでも残せる。

領域と関数は [式 (M1),(M2)](MOMENTS.md) の \(B=0\) の場合で、\(a_1\le\cdots\le a_m\) とする。\(T=T_K\) は木全体を使い、\(\widehat T\) は深さ2までの和を使う。左端 \(\lambda_0=\log(1+r)\) と対数幅 \(\ell_i=-\log(1-a_i)\) に対する直線方向を \(v_0,v_i\) とする。点においてのみ領域条件を課す。変分の方向は自由でよい。
\[
 F\in\{\widehat T,\,T-\tfrac14\widehat T\},\qquad
 \|v\|_*^2=v_0^2+(\sum v_i)^2+\sum v_i^2 .
\]

**定理41。** 段数 \(m\) と \(K\in[4.03,4.36]\) によらない \(\epsilon,c>0\) があり、次のどちらかなら
\(F''\ge c\|v\|_*^2\) が成り立つ。

1. \(a_{m-2}\le\epsilon\)。\(m<3\) ならこの条件は空とする。端点も全ての幅も同時に動かせる。
2. 先頭の \(j\) 幅が \(a_i\le\epsilon\) で、\(v_0=0,\ \sum_{i\le j}v_i=0,\ v_i=0\ (i>j)\)。この場合は、先頭の \(j\) 幅の非減少性だけを課せばよい。後ろの幅と個数に (M1) 以外の条件はない。

従ってこの範囲で、先行資料の (a) と (b) に \(\theta=3/4\) が使える。\(T\) 自身の下限も従う。この \(\epsilon,c\) の具体的な数値は与えない。**任意の粗い幅列で全ての向きを同時に動かす (E) は、この結果では未解決である。** とくに、段数が大きいだけでは \(a_{m-2}\) の十分な小ささを意味しない。主定理にこの条件を付ける必要はない。

## 2　証明

* [連続部分のモーメント](MOMENTS.md) により、先頭を連続化したときの曲率係数が、末尾の線形作用の三つのモーメントと定数項の偏微分から求まる。
* [全ての末尾に共通な比較式](COMPARISON.md) で、その係数が与える積分二次形式の下限 (W3) を示す。[区間検査](../logs/wide_check.txt) は780,958節、採択372,995箱。両方の関数と \(d\) の二端を調べる。採択した箱での比較方程式には延べ40,208,824小区間を用いる。
* [分離の証明](LIMIT.md) の (W8) を使う。第二の場合は同補論 §3 の最後の評価で直ちに従う。第一の場合は \(n=2\) とし、先頭を全て吸収して連続長 \(B\) と末尾の二幅を残す。最大対数幅 \(\mu\) は \(-\log(1-\epsilon)\) 以下なので、(W8) の誤差は \(O(\sqrt{3\mu})\|v\|_*^2\) である。
* [末尾2段の行列](PAIR.md) の (W13) から、吸収した後の二階微分は \(c_0(v_0^2+(\sum v_i)^2+\sum_{i>m-2}v_i^2)\) 以上である。\(c_0>0\) は共通に取れる。[行列検査](../logs/wide_pair.txt) は115,036節、採択54,234箱。小さな \(\epsilon\) を取れば誤差を吸収でき、第一の場合も従う。1段には前に幅0と速度0を追加すればよい。

[式 (W12)](LIMIT.md) は、全ての階段での最良の下限を、連続部分と \(N\) 個の幅だけを扱う問題で近似する。誤差は \(O(1/\sqrt{\log N})\)。[主要部の二次形式](FORMULAS.md) には変数の数を固定しないときの恒等式を別に記した。

## 3　再計算

親の astra29-bellam で実行する。Python の標準ライブラリと C++20 を使う。数値計算の前提は [演算](../ARITHMETIC.md) と [係数の包](../fine/ARITHMETIC.md) に従う。

    python3 -B wide/direct.py
    python3 -B wide/identity.py
    python3 -B wide/shape.py
    python3 -B wide/pair.py
    python3 -B wide/check.py

[形状](shape.cpp)、[残る4変数](pair.hpp)、[箱の分割](pair.cpp) を参照。最後のコマンドは記録の集計である。[直接の二重和](../logs/wide_direct.txt) と [接尾の恒等式](../logs/wide_identity.txt) は有理数の検算で、算術の包含検査とは別である。末尾2段では [実際の行列コードと別の有理数計算を照合](../logs/wide_sample.txt) した。

    for mode in mp san dyadic
    do
        python3 -B wide/shape.py "$mode"
        python3 -B wide/pair.py "$mode"
    done
    python3 -B wide/check.py logs/mp

[別のコンパイラと MPFR](../logs/mp/wide_check.txt)、サニタイザによる [形状](../logs/wide_shape_san.txt) と [末尾2段](../logs/wide_pair_san.txt)、二進有理数の端点比較による [形状](../logs/dyadic/wide_shape.txt) と [末尾2段](../logs/dyadic/wide_pair.txt) の記録を分けた。同じ被覆と数式の実装を共有する。
