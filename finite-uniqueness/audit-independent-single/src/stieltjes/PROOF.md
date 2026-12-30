# 定理42　幅を固定した階段の左端の大域的な一意性

**更新。** [定理47](GLOBAL.md) で以下の (S7),(S17) をともに外した。任意の幅列を扱う証明では、まず [正の分数への分解](RESIDUE.md) §§1–2、[同次作用](ORDERLESS.md) §§2,5、[一段の下限 (S38)](COMPARISON.md) を用い、[必要な位置だけの比較](GLOBAL.md) からこの文書の (S14) に進めばよい。元の十分条件では [多項式の検査](cross.py) を使わずに済み、さらに係数比そのものの全区間での単調性がある。

[一括証明](../single/PROOF.md) の補足。ここでの変数は [階段](../BASE.md) の \(r=q_0\)。\(q_i=r+v_i,\ v_i=\sum_{j\le i}a_j,\ Q=r+A,\ A=v_m,\ P=\prod (1-a_j)\) とする。\(r\) とともに \(Q\) も動く。

**定理42。** 幅 \(0<a_i<1\) の順序と総量によらず、木から得る \(H(r),G(r)-A\) は正測度のスティルチェス変換である。さらに
\[
       a_1\le\cdots\le a_m,\qquad a_m\sum a_i^2\le P,\qquad
       A<\sqrt{3\sqrt 3/2}                                                    \tag{S7}
\]
なら次が成り立つ。

1. 任意の \(K\ge0\) について \(T_K=C+dH-KG\) は、\(r>0\) 全域で共通の座標 \(-H(r)\) の狭義凸関数になる。臨界点はただ一つで大域的最小点である。元の座標でも最小点の左で正の二階微分を持ち、その右では変曲点が高々一つである。
2. オッズ \(\mathcal K(r)=(C+dH)/G\) も \(0<r<\infty\) で臨界点がただ一つ、その点で大域的最小値をとる。最小点の左では \(r\) で狭義凸、全体で
\[
                 u(r)=\int_1^r\frac{-H'(z)}{G(z)^2}\,dz                       \tag{S12}
\]
の狭義凸関数である。固定した \(K\) を選び直す操作は要らない。

たとえば \(a_m\le.32,\ -\log P\le1.1\) なら \(A\le1.1\) で \(a_m\sum a_i^2\le .32^2\cdot1.1<e^{-1.1}\)。従って [補題 R](../RATIO.md) の対象の幅や、先行資料の [広い領域](../wide/MOMENTS.md) の非減少な幅を全て扱える。[順序を外す補論](ORDERLESS.md) は、条件 (S7) 全体をより局所的な (S17) に置き換える。特に \(L-A\le.074,\ a_i\le.31\) だけで、**順序にも総和にも条件を課さず**同じ結論になる。任意の順序・大きさの4段までも扱える。また [式 (S23)](ORDERLESS.md) は全ての幅で分数の係数比を上下から抑える。

正の幅一つ又は二つの場合には \(G=A\) で、条件 (S7) は不要である。これは残りの幅を動かした同時最適化の結果とは異なる。ここには局在化や区間演算による判定がない。

## 1　核の単調性

[分解の証明](RESIDUE.md) により
\[
 H(r)=\int\frac{d\mu(x)}{r+x},\qquad G(r)=A+\int\frac{R(x)d\mu(x)}{r+x}.
\]
\(\mu\) の総質量は \(A\)、0の質量は \(a_1\)、支持は \([0,v_{m-1}]\) にある。\(R(0)=0\)。条件 (S7) から \(R\) は非減少である。以後の議論にはこの測度上の単調性だけで足りる。特に \(m=2\) なら \(\mu=a_1\delta_0+a_2\delta_{a_1}\) なので \(R\) はこの測度上で0である。

\(\alpha=1/P-1,\ \delta=\alpha-A>0,\ d=\delta+\alpha r,\ C=(1+r)/P\) とすれば
\[
 T_K=\frac{1+r}{P}+\alpha A-KA+\int\frac{L_K(x)}{r+x}\,d\mu(x),
 \qquad L_K(x)=\delta-\alpha x-KR(x).                                        \tag{S13}
\]
\(L_K\) は狭義減少である。次の記号を使う。
\[
 W_j=\int\frac{d\mu(x)}{(r+x)^j},\quad V_j=\int\frac{R(x)d\mu(x)}{(r+x)^j},
 \quad I_j=\int\frac{L_K(x)d\mu(x)}{(r+x)^j}.
\]
\(L_K\) と \(1/(r+x)\) が同じ向きに単調で、\(R\) は逆向きだから
\[
 \frac{I_{j+1}}{W_{j+1}}\ge\frac{I_j}{W_j},\qquad
 \frac{V_{j+1}}{W_{j+1}}\le\frac{V_j}{W_j}\qquad (j\ge0).                     \tag{S14}
\]
これは重みを \((r+x)^{-j}\) で変えた確率測度について共分散の符号を取ったもの。第一の不等式は \(m\ge2\) なら厳密である。

## 2　比較式

\(T_K'=1/P-I_2,\ T_K''=2 I_3\)。\(b=W_3/W_2\) とおくと
\[
               T_K''+2b T_K'\ge 2b/P.                                       \tag{S15}
\]
\(s=-H\) に対して \(s'=W_2,\ s''/s'=-2b\) だから
\[
                  \frac{d^2 T_K}{ds^2}\ge\frac{2W_3}{P W_2^3}>0.
\]
また \(G_s=-V_2/W_2\) は非増加。\(r\downarrow0\) で \(T_K\sim a_1\delta/r,\ r\to\infty\) で \(T_K\sim r/P\)。両側で発散するので最小点が存在し一意である。

\(T_K'\le0\) なら \(I_j\ge W_j/(P W_2)>0\ (j\ge2)\) であり、二階以上の導関数は偶数階が正、奇数階が負になる。さらに \(j\ge1\) で
\[
       (I_j/W_j)'=-j\frac{W_{j+1}}{W_j}
                       \left(\frac{I_{j+1}}{W_{j+1}}-\frac{I_j}{W_j}\right).
\]
従って \(m\ge2\) なら \(I_3/W_3\) は \(\delta\) から
\[
 \frac1A\left[\delta A-\alpha(A-1+P)-K\{(A^2-\sum a_j^2)/2-A+1-P\}\right]
\]
へ狭義減少する。右辺は (S6) を用いた。これが負のときに限り有限の変曲点が一つある。\(m=1\) のときは \(I_3=\delta W_3\) である。

## 3　オッズそのものの曲率

各 \(r\) で \(K=\mathcal K(r)>0\) を選び、その値を固定した \(T_K\) を微分すれば
\[
 T_K'=G\mathcal K',\qquad T_K''=G\mathcal K''+2G'\mathcal K'.
\]
\(G'=-V_2,\ c=V_2/G\) とすれば (S14) とコーシーの不等式から
\[
       0\le c\le W_2/W_1\le b.
\]
従って (S15) から
\[
 \mathcal K''+2(b-c)\mathcal K'\ge\frac{2b}{PG},
 \qquad
 \frac{d^2\mathcal K}{du^2}\ge\frac{2G^3 W_3}{P W_2^3}>0.                    \tag{S16}
\]
後者には \(u''/u'=-2(b-c)\) を用いた。\(G(0+)\) は有限、\(G(\infty)=A\) だから両端でオッズも発散する。臨界点は必ず存在し一つだけである。\(\mathcal K'\le0\) なら元の \(r\) に対しても \(\mathcal K''\ge2b/(PG)>0\)。また \(\mathcal K'\) の符号を二分すれば最適な \(r\) を求められる。

## 4　計算による照合

以下は証明には使わない。Python の標準ライブラリで実行する。

    python3 -B stieltjes/check.py

[照合用プログラム](check.py) と [記録](../logs/stieltjes.txt) を参照。


    python3 -B stieltjes/joint.py
    python3 -B stieltjes/convex.py
    python3 -B stieltjes/gain.py

[joint.py](joint.py) は [条件 (S17) と式 (S24)](ORDERLESS.md) を [54組の幅列](../logs/stieltjes_joint.txt) で照合する。最後の二つは追加した [定理43の比較](COMPARISON.md) と [利得の一階の評価・二階の反例](GAIN.md) に使う。前者の係数比の評価には [32個の有理数の比較](../logs/stieltjes_convex.txt)、後者には [二変数と一変数の係数検査](../logs/stieltjes_gain.txt) が入る。

## 5　長さ制限を外す

* [定理44–45](POSITIVE.md) は全ての幅列で \(H-H_c,(G_c-G)/r\) の完全単調性と、利得の差 \(G_c-G\) の狭義減少を示す。根の一段ごとの比較に、後ろの作用で符号が保存される多項式列を使う。定理43の折れ線の比較や (S31),(S32) は必要ない。
* [定理46](THRESHOLD.md) は \(G_c-G\) の各次数で符号が保たれる \(r\) の範囲を決め、境界未満の任意の \(r>0\) に反例を与える。
* [定理47](GLOBAL.md) は、順序と総和が任意の場合にも (S14) を示す。全ての幅を固定したときの左端の大域的一意性が無条件になる。

    python3 -B stieltjes/order.py
    python3 -B stieltjes/cross.py
    python3 -B stieltjes/extra.py

順に [微分次数の全域検査](../logs/stieltjes_order.txt)、[多項式の係数と補間](../logs/stieltjes_cross.txt)、[有理数での照合](../logs/stieltjes_extra.txt)。最後のプログラムは式の確認用で、証明に必要な数値検査には含めない。
