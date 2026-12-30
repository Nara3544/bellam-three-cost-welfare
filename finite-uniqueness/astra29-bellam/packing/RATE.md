# 定理52　固定得点での有限支持の損失と最適な幅の分布

[定理50](PROOF.md) の最大値を \(V_m\)、[定理51](LIMIT.md) の値を \(V_\infty\) とする。ここでは \(w=v\)。記号は (P9) と同じで、\(\alpha,\beta\) はその一意な最適点、\(q=U-\beta,\ W=q+\alpha,\ t=\beta-\alpha\)。微分可能性を追加しない。

## 1　主張

\(H(\alpha,\beta)=\log W+t/q\) とする。密度の制約の乗数 \(\lambda\) には次を使う。
\[
 \lambda=\begin{cases}
    0 & H(\alpha,\beta)<\log v,\\
    n(\alpha)/(1/q-1/W) & H(\alpha,\beta)=\log v,\ \alpha>0,\\
    n(\beta)q^2/\beta & H(\alpha,\beta)=\log v,\ \alpha=0 .
          \end{cases}                                                         \tag{P14}
\]
\(n\) は \([d,L]\) で絶対連続であり、ほとんど全ての点における導関数を使って
\[
   a(x)=n'(x)+\lambda/q^2,\qquad Z_*=\int_\alpha^\beta\sqrt{a(x)}\,dx .
\]
このとき
\[
  \boxed{\quad \lim_{m\to\infty}m(V_\infty-V_m)=Z_*^2/2 .\quad}                \tag{P15}
\]
また、各 \(m\) で任意の最大化分布を選ぶと、対応する (P2) の区間の左端 \(x_{i-1}\) について
\[
         \frac1m\sum_{i=1}^m\delta_{x_{i-1}}
        \ \Longrightarrow\ \frac{\sqrt{a(x)}}{Z_*}\,
                            {\bf1}_{[\alpha,\beta]}(x)\,dx .                  \tag{P16}
\]
\(Z_*\) は正かつ有限。得点に対する積分の誤差のほか、費用の実現に必要な (P13) の超過分が \(\lambda/q^2\) に現れる。これは [本来の厚生比の展開](../differences/PROOF.md) とは異なる問題に対する係数である。

## 2　乗数と端点

(P12) の最適密度を \(g_*={\bf1}_{[\alpha,\beta]}\) とする。そこでの \(k\) は
\[
 k(\alpha)=1/q-1/W,\qquad k(\beta)=k(\alpha)+t/q^2,
 \qquad H_\alpha=-k(\alpha),\quad H_\beta=k(\beta).
\]
制約が緩いとき、また \(g_*=1\) が \((d,L)\) 全体に成り立って \(d>0\) のときは \(\lambda=0\) が使える。他の場合で \(\alpha>0\) なら、(P12) と連続性より \(n(\alpha)=\lambda k(\alpha)\)。\(\alpha=d>0\) で \(g_*\) が全域を覆わないことは \(\lambda>0\) に反する。よって (P14) でよい。

\(\alpha=0\) で \(\beta<L\) なら \(\beta\) での等式から (P14) が出る。\(\alpha=0,\ \beta=L\) で制約が等号のときは、区間内で \(k(x)=x/q^2\)、\(n(x)/x\) は非増加だから同じ乗数が使える。従ってどの場合も、許された区間の指示関数 \(g\) について
\[
 \int n(g_*-g)\ge\lambda\int k(g_*-g)
    \ge\lambda\big(\mathcal H(g_*)-\mathcal H(g)\big).                        \tag{P17}
\]
後者は \(1/Z\) の凸性による。\(L=U\) の場合も各指示関数の台の上端は \(U\) より小さく、積分の差を取れる。

## 3　下限

(P2) で任意の最大点を取り、その全区間の両端を \(\alpha_m,\beta_m\)、\(q_m=U-\beta_m\) とする。(P13) により連続側でもこの区間は許される。定理51の収束と一意性より
\[
                       (\alpha_m,\beta_m)\to(\alpha,\beta).
\]
実際、正の極限値より区間の長さは0から離れ、\(q_m e^{(\beta_m-\alpha_m)/q_m}\le v\) より \(q_m\) も0から離れる。従って部分列極限が取れる。また得点積分と左長方形和の差が消えるので、最大の幅も0に行く。これは長さが正ならどの区間でも左長方形の誤差が正であることとコンパクト性による。

各区間を \([x,y]\)、長さを \(b=y-x\) と書く。(P17),(P13) と \(-\log(1-z)-z\ge z^2/2\) により
\[
 V_\infty-V_m\ge\sum_{[x,y]}
     \left[\int_x^y (y-s)n'(s)ds+\frac{\lambda b^2}{2q_m^2}\right]
 \ \ge\ \frac12\sum_{[x,y]} b^2\big(n'_-(y)+\lambda/q_m^2\big).              \tag{P18}
\]
凹関数の片側微分は非増加。左端で非有界な場合も、両端を除いた区間の積分公式から連続性を使って広義積分の公式を得る。これが上で用いた絶対連続性も示す。

\(c_{m,i}=b_i\sqrt{n'_-(x_i)+\lambda/q_m^2}\) と置くと \(\sum c_{m,i}\to Z_*\)。端点から離れた部分はリーマン和、端付近は対応する積分で上から抑えられる。(P18) とコーシーの不等式より (P15) の下限が出る。


## 4　上限と密度

\([\alpha,\beta]\) 上の任意の正の連続な確率密度 \(r(x)\) による \(m\) 等分を考える。端点を \(O(1/m)\) だけ内側へ動かす場合には、全ての分割点を同じアフィン写像で動かす。動かした端点を \(\alpha',\beta'\)、\(q'=U-\beta'\) とする。この分割では
\[
 \begin{aligned}
 m\sum_i[-\log(1-b_i/q')-b_i/q']&\longrightarrow
               J_r=\frac1{2q^2}\int_\alpha^\beta\frac{dx}{r(x)},\\
 m\sum_{[x,y]}\int_x^y(y-s)n'(s)ds&\longrightarrow
               \frac12\int_\alpha^\beta\frac{n'(x)}{r(x)}dx .
 \end{aligned}                                                               \tag{P19}
\]
実際 \(mb_i\) は有界で区間内の \(1/r\) との差は一様に0へ行く。対数では三次以上の和は \(O(m^{-2})\)。二つ目は \(n'\) が連続なら平均値の公式で従い、一般の場合は \(m(y-s)\) の有界性から \(L^1\) 近似で従う。

制約に真の余裕があれば動かす必要はない。等号で \(\alpha>0\) なら \(\alpha\) を \((J_r+\varepsilon)/(m k(\alpha))\) 増す。等号で \(\alpha=0\) なら \(\beta\) を \((J_r+\varepsilon)/(m k(\beta))\) 減らす。任意の \(\varepsilon>0\) について、十分大きい \(m\) では (P19) の超過分を払える。移動で失う得点積分の \(m\) 倍の極限は \(\lambda(J_r+\varepsilon)\)。\(n(\alpha)=0,\ \alpha>0\) の場合も含めて同じである。左端が \(d\) の区間列も (P5) で実現できる。

従って \(\varepsilon\downarrow0\) として
\[
   \limsup m(V_\infty-V_m)\le \frac12\int_\alpha^\beta a(x)/r(x)\,dx.
\]
正の連続な確率密度について右辺の下限は \(Z_*^2/2\)。下からはコーシーの不等式。上からは \(\sqrt a\) を \([\eta,1/\eta]\) に切り、正規化する。固定した \(\eta>0\) のこの単調関数は、区間の等分点の線形補間と正規化により、ほとんど至る所で連続密度の極限にできる。積分ではまず固定した上下界と \(a\) の可積分性を使う。続いて \(\eta\downarrow0\) では切った平方根とそれで \(a\) を割った量がともに \(1+\sqrt a+a\) 以下である。これで (P15) が示された。

最後に (P18) と (P15) より
\[
    m\sum_i(c_{m,i}-Z_*/m)^2\to0,\qquad
    \sum_i |c_{m,i}-Z_*/m|\to0 .
\]
任意の連続試験関数に対し \(c_{m,i}\) を重みとする和は §3 と同様のリーマン和である。よって (P16) も従う。

