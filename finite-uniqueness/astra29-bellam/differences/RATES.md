# 保証値の簡単な挟み撃ちと最良定数

## 定理11

[定理9](PROOF.md) の \(g_m=\gamma_{m+1},\ m\ge7\) を用いる。極限値 \(\Gamma=g^{[0]}\)、一次係数 \(C=g^{[1]}\) に対し
\[
 \begin{gathered}
 \beta_m=\frac{C}{g_m-\Gamma}-m,\qquad \beta=-g^{[2]}/C,\qquad
 A_m=m(\beta_m-\beta),\qquad A=\beta^2-g^{[3]}/C,\\
 \boxed{\quad\beta_m\downarrow\beta,\qquad A_m\uparrow A\quad}
 \quad\text{いずれも狭義。}
 \end{gathered}
\]
ここでの \(A_m\) は補正項で、階段の総幅とは別である。従って
\[
 \begin{split}
 \Gamma+\frac C{m+\beta_7}&\le g_m<\Gamma+\frac C{m+\beta},\\
 \boxed{\quad \Gamma+\frac C{m+\beta+A/m}
            <g_m\le\Gamma+\frac C{m+\beta+A_7/m} .\quad}                     \tag{D4}
 \end{split}
\]
各行で \(\Gamma,C\) を固定し、下の行では \(\beta\) も固定すると、左右に使った最後の補正定数はそれぞれ最良である。初期端での等号と無限遠での極限から従う。実用上は以下の有理数だけでもよい。
\[
 \boxed{
 .80150373513418+\frac{.14064679549108}{m+.668648+.762337/m}
 <g_m<
 .80150373513419+\frac{.14064679549109}{m+.668647+.687583/m}
 }                                                                        \tag{D5}
\]
[電算結果](../logs/rates.txt) では
\[
\begin{array}{ll}
 .66864795043093<\beta<.66864795043094,&
 .76687413727115<\beta_7<.76687413727116,\\
 .76233685441488<A<.76233685441489,&
 .68758330788151<A_7<.68758330788152 .
\end{array}
\]

さらに \(z_m=g_m\) または \(K_m\) とし、\(1\le j\le4\) について
\[
 D_j(m)=\frac{m^{j+1}}{j!}(-1)^j\Delta^j z_m
                    \quad\text{は狭義増加し }z^{[1]}\text{ に収束する。}  \tag{D6}
\]
特に
\[
      \frac{49(\gamma_8-\gamma_9)}{m^2}
       \le \gamma_{m+1}-\gamma_{m+2}<\frac{C}{m^2}
\]
の二つの定数は最良である。左の分子は \(0.100227390889\ldots\) である。

## 証明

### 二つの補正項

\(h=1/m,\ H_*=1/2500,\ s=h/H_*\)。\(Y(h)=\sum_{i=0}^{10}g^{[i+1]}h^i,\ Y^*=(g_m-\Gamma)/h\)。[定理9](PROOF.md) (D2) で厚生比側の丸め前の上限 \(E_g\) を用いると
\[
 |Y^*-Y(h)|\le (E_g/H_*)s^{11},\qquad Y^*>.14\quad(m\ge2500).
\]
下限は \(C\) から残りの絶対値上限を引く。\(P(h)\) を \(C/Y(h)\) の10次までとし、係数は \(p_0=1,\ p_j=-\sum_{i=1}^j g^{[i+1]}p_{j-i}/C\)。すると
\[
 \big|C/Y^*-P(h)\big|\le E_Ps^{11},\qquad
 E_P=\frac{1}{.14}
 \left(\sum_{i+j\ge11}|p_i g^{[j+1]}|H_*^{i+j}
       +\frac{E_g}{H_*}\sum_i |p_i|H_*^i\right).
\]
ここで各添字は0〜10。これは \(P Y^*-C\) の低次が相殺することから従う。従って
\[
 \begin{split}
 \left|\beta_m-\sum_{i=0}^9p_{i+1}h^i\right|
 &\le(E_P/H_*)s^{10},\\
 \left|A_m-\sum_{i=0}^8p_{i+2}h^i\right|
 &\le(E_P/H_*^2)s^{9}.
 \end{split}
\]
\(p_1=\beta,\ p_2=A\)。[rates.py](rates.py) の transforms は (D3) と同じ評価を \(\beta_m,-A_m\) に適用する。\(m\ge2500\) で前者の1〜3階、後者の1〜2階の交代差分は全て正である。有限側では [値表](../values.csv) の十進端点と \(\Gamma,C,\beta\) の区間により \(m=7,\ldots,2499\) で同じ不等式を検査した。特に主張の単調性が成り立つ。

### 規格化した階差

( D2 ) の多項式部分の規格化した階差を \(h\) の関数と見る。(D3) を導いた積分で \(w=t_1+\cdots+t_j,\ 0\le w\le j\) とすると、この関数は
\[
 P_j(h)=\sum_{n=1}^{11}z^{[n]}\binom{n+j-1}j
    h^{n-1}\int_{[0,1]^j}(1+hw)^{-n-j}\,dt.
\]
\(n=1\) の項は \(-P_j'\) に少なくとも \(z^{[1]}j(j+1)/(2(1+jH_*)^{j+2})\) を寄与する。これは \(\int w\,dt=j/2\) を使えばよい。\(n\ge2\) の部分では
\[
 \frac{d}{dh}\frac{h^{n-1}}{(1+hw)^{n+j}}
 =\frac{h^{n-2}((n-1)-(j+1)hw)}{(1+hw)^{n+j+1}}\in[0,(n-1)H_*^{n-2}].
\]
従って
\[
 L_j=\frac{z^{[1]}j(j+1)}{2(1+jH_*)^{j+2}}
      -\sum_{n=2}^{11}\max(0,z^{[n]})\binom{n+j-1}j(n-1)H_*^{n-2}
\]
を \(-P_j'\) の下限にできる。\(|D_j(m)-P_j(h)|\le 2^j E_z s^{11-j}/(j!H_*^{j+1})\)。比較する二つの段数での誤差を払い、\(h-1/(m+1)=h^2/(1+h)\) を使うと
\[
 m^2(D_j(m+1)-D_j(m))\ \ge\
            L_j/(1+H_*)-\frac{2^{j+1} E_z}{j!H_*^{j+3}}.
\]
プログラムの scaled は \(j=1,\ldots,4\) で右辺が正であることを有理数で確認する。また \(P_j(0)=z^{[1]}\)。有限側では table が階差を有理区間で逐次計算し、規格化した隣接二点の差を直接検査した。これで (D6) と定理が従う。
