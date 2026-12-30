# 段数も動くときに、無限遠での勾配消失を排除する

[勾配法](DESCENT.md) の \(E=\log f,\ f=\mathcal K,\ \sigma,\ {\cal D}_m\) を使う。以下は階段の最適性も順序も仮定しない解析的な補題である。特に区間検査の入力値はない。

**補題17a。** \(m\) が任意に動く列で \(m\sigma\to0\) なら、ある正の定数 \(c,C\) により、十分先では
\[
      c<r,A<C,\qquad \max_i a_i<1-c,\qquad f<C .                       \tag{E1}
\]
幅0を許す。議論は収束部分列に移ってよい。定数の値は求めない。微分の方向を \(V=(\dot r,\dot a)\) とし、
\[
 -\dot E\le\sigma\left[(\dot r/r)^2+
     \sum_i\{((\dot a_i)^+/(1-a_i))^2+((\dot a_i)^-/a_i)^2\}\right]^{1/2} . \tag{E2}
\]
これはコーシーの不等式。\(a_i=0\) では \(\dot a_i\ge0\) とし、負の成分の商は0。右辺の角括弧の平方根が \(O(m)\) の降下方向に対し、左辺に正の下限があることは許されない。

## 1　接頭関数と接尾測度

記号は [BASE](../BASE.md) と [SCALAR](../SCALAR.md) に従う。ただしここでは \(h_i(t)\) を \(W_i(t)\) の \(-d\) の係数とする。\(h_0=1,\ h_m(1)=1+H\)。接尾の正測度を \(\lambda_i=\delta_1+\nu_i\)、\(H_i=\nu_i(1),\ J_i=\nu_i(t)\) とする。\(q_i H_i+J_i=Q-q_i,\ \lambda_i(h_i)=1+H\)。
\[
 u_i=a_i/q_{i-1},\quad L=\sum_i u_i,\qquad L_i=\sum_{j\le i}u_j .
\]
\(L\) はここでは対数でなく左長方形和である。次を使う。
\[
\begin{gathered}
 1\le h_i(t)\le1+(p_i+t)L_i,\quad h_i(1)\ge1+L_i,\quad
 L\le H\le(1+A)L,\quad H\le A/r,\\
 X_i:=\sup_{0\le t\le1}|(1-t)h_i'(t)|
       \le (1+p_i)(1+\log(1+p_i))L_i .                                   \tag{E3}
\end{gathered}
\]
最初の上限は第 \(i\) 段の \(t\) から逆にたどる。各段 \(j\) の直後の重みの和は1以上、\(q_j+x\) の積分は \(q_i+t\) なので、\(x\) の積分は \(p_i+t\) 以下。各段で重みの増分は \(a_j x/(q_{j-1}+a_j(1-x))\) の積分である。根だけを数えれば下限、根から始めた場合は \(x\) の積分は \(1+J_j\le1+A\)。最後の \(H\le A/r\) は \(rH+J_0=A\) である。

(B1) で \(\ell_j=a_jP_i/P_j,\ y_j=(1-t)\ell_j,\ g_j=a_j-y_j,\ z_j=q_{j-1}+y_j\) と書く。
\[
 h_i(t)=1+\sum_{j\le i}\frac{g_jh_{j-1}(y_j)}{z_j},\quad
 (1-t)h_i'(t)=\sum_{j\le i}
 \left[(y_j+g_j y_j/z_j)\frac{h_{j-1}(y_j)}{z_j}
            -\frac{g_j y_j}{z_j} h_{j-1}'(y_j)\right].                    \tag{E4}
\]
\(y_j+g_j=a_j,\ g_j/(1-y_j)\le a_j\) より
\[
 X_i\le(1+p_i)L_i+\sum_{j\le i}(a_j^2/q_j) X_{j-1}.
\]
最後の係数は \(a_j/(1+p_{j-1})\) 以下。固定した \(i\) まで \(L_i\) を共通に使い、右辺を更新するたびに \(1+p_j\) で割ると上限の増分は \(a_j L_i/(1+p_j)\) 以下。右長方形和で (E3) を得る。

## 2　大きい総幅

幅 \(a=a_i\) の直前を \(q=r+p=q_{i-1}\)、直後を \(Z=q+a\)、残りの和を \(S=Q-Z\) とする。\(K=f,\ B=d/(KG)=1/(C/d+H)\le1/(1+L)\)。直接微分により
\[
 (1-a)E_{a_i}=1+(Q+a)H/(KG)
         +(1-a)B\,H_{a_i}-(1-a)G_{a_i}/G .                                \tag{E5}
\]
ここには停留条件を使わない。利得だけの行について [COMPACT](COMPACT.md) §2 の (C5) の右辺に \(b=0\) を入れると
\[
 G_{a_i}\le 1+p/2+J_i+2p H_i .
\]
実際、後続の分母の微分は非正である。質量の微分については、積分変数を \(t\)、\(s=1-t,\ y=as,\ T=t+y\) として
\[
 \begin{aligned}
 H_{a_i}={}&\lambda_i\left(s h_{i-1}'(T)
      +\frac{tq}{(q+y)^2}h_{i-1}(y)+\frac{at s}{q+y}h_{i-1}'(y)\right)\\
 &-\sum_{j>i}\lambda_j\left(
 \frac{a_j t\, h_{j-1}(a_j(1-t))}{(q_{j-1}+a_j(1-t))^2}\right).
 \end{aligned}                                                             \tag{E6}
\]
各段の二分岐と後続の分母をそのまま微分した。

\(A\ge32,\ S\le1\) とすると \(q\ge A-2,\ J_i\le S,\ H_i\le S/Z\)。\(G\ge A\) と合わせて \(G_{a_i}/G\le 5/8\) である。(E6) 第1行で負になり得る二項は根では0で、\(1-a\) を掛けた絶対値の和は高々
\(X_{i-1}(H_i+a J_i/q)\)。第2行の和は (E3) より \(S(1+S)(Z^{-2}+L/Z)\) 以下。よって絶対定数 \(c_0>0\) を十分小さく取れば、\(S\le c_0/(1+\log(1+A))\) の全ての \(i\) について
\[
                         (1-a_i) E_{a_i}\ge1/4 .
\]
末尾からこの長さを初めて覆うまでの幅を、境目の幅を含めて取ると、和は \(4\sqrt m\,\sigma\) 以下。\(A\le m\) と \(m\sigma\to0\) に反する。従って \(A\) に上限がある。

## 3　1に近い幅と大きな \(r\)

以下、定数は \(A\) の上限に依存してよい。\(r\) が小さいとき \(h_i'\) の符号を仮定してはならない。代わりに \(s=1-t\to0\) で
\[
 s h_i'(t)\ge-(1+O(\sqrt s))h_i(t)-O(\sqrt s)L                            \tag{E7}
\]
を一様に示す。

まず \(p_k\le1/4,\ 0\le x\le1/4\) で
\[
             x h_k'(x)\le (1+O(x+p_k))h_k(x).
\]
実際 \(D=\sum_{j\le k}a_j/q_j\) とする。(E4) の \(y_j\ge9a_j/16,\ z_j\ge9q_j/16,\ g_j\le a_j(p_i+x)\) が全ての \(i\le k\) に使える。従って \(U=\sup_{i\le k,x}(h_i(x)-1)/(p_i+x)\) は \(U\le(16/9)D+p_k U\) （分母0は除外）を満たし、\(U=O(D)\)。また \(h_k(x)\ge 1+(3/4)xD\)。\(M=\sup_{i\le k,x}|h_i'(x)|\) に対し (E4) を \(1-x\) で割ると \(M\le O(D)+p_k M/(1-1/4)\) なので \(M=O(D)\)。最初の和のうち \(\sum\ell_j h_{j-1}(y_j)/z_j\) は \(g_j\ge x\ell_j\) により \(x\) を掛けて \(h_k(x)\) 以下、残りは微分のままで \(O(h_k(x))+O(p_k D)\) 以下。これで小さい \(x\) の評価が出る。

(E4) に戻る。\(q_{j-1}<\sqrt s\) なら \(p_{j-1}<\sqrt s,\ y_j\le s\) なので、小さい \(x\) の評価により負の項の総和は \(-(1+O(\sqrt s))h_i(t)\) 以上。残りの \(q_{j-1}\ge\sqrt s\) では \(y_j/z_j\le\sqrt s\) と (E3) より同じ項の絶対値の和は \(O(\sqrt s)L\) 以下。これで (E7) を示した。

いま \(a=a_i\to1\) とする。(E6) に \(1-a\) を掛ける。\(1-T=(1-a)s\)、\(H_i\le S/Z=O(1)\) と (E7) より最初の項は
\[
        \ge -\nu_i(h_{i-1}(T))-o(1)(1+H)
\]
である。第2項は正または0、第3項は \(as/(q+y)\le1,\ t/(1-y)\le1\) より大きさが \(O(1-a)L\) 以下（積分後も同じ定数倍）。後続の和も \(Z\ge a\) より \(O(1-a)(1+L)\)。一方
\[
 \nu_i(h_{i-1}(T))\le1+H-h_i(1),\qquad h_i(1)\ge1+L_i\ge c_1(1+H)
\]
である。実際 \(L-L_i\le S/Z=O(1)\)、(E3) を使った。\(G\ge a,\ G_{a_i}\le O(1)\) なので (E5) から
\((1-a) E_{a_i}\ge c_1-o(1)\)。これは \(\sigma\to0\) に反する。従って全ての \(a_i\) は1から一様に離れる。

また \(r\to\infty\) なら \(H\le A/r,\ L\le A/r\) であり、各段の分母の微分の和から \(G_r\le0,\ |r H_r|=O(A/r)\)。後者は (E6) の第2行を全段に拡張すればよい。\(E_r\) の分子のうち \(C,d\) を微分する項は \((1+AH/(KG))/(1+r)\) なので、\(rE_r\ge1-o(1)\) となり矛盾する。

## 4　相対幅の伸縮

これ以降 \(A,r\) は有界、幅は1から離れる。従って \(P\) に正の下限がある。以下の \(O\) 定数はこの三条件のみによる。幅の順序は自由である。

\[
 \delta_i=a_i/q_i,\quad 0\le\alpha_i\le1,\quad \beta\in\{0,1\},
 \qquad D_i=\beta+\sum_{l\ge i}\alpha_l\delta_l,\quad
 \dot r=rD_1,\quad\dot a_i=a_i(D_i-\alpha_i).
\]
すると \(\dot q_{i-1}=q_{i-1}D_i,\ \dot u_i=-\alpha_i u_i,\ \dot Q=\beta Q\)。動かす幅の大きさを
\[
 b=\sum_i a_i(D_i+\alpha_i)
          \le\beta A+2\sum_i a_i\alpha_i
\]
で測る。和を交換して \(p_l\delta_l\le a_l\) を使った。(E2) の平方根は \(O(m)\) である。実際 \(D_1\le1+m,\ (\dot a_i)^-\le a_i,\ \sum|\dot a_i|\le b\)。

次が重要な評価である。\(j_0\) を \(\beta=0\) なら \(\alpha_i\ne0\) となる最後の段、\(\beta=1\) なら \(m\) とする。方向0を除く。
\[
 \begin{aligned}
 \dot G&=\dot A+O(Ab),\\
 \dot H&=-\sum_i\alpha_i
       \lambda_i\!\left(\frac{u_i t}{(1+u_i(1-t))^2}\right)
                    +O(bL_{j_0-1}+A).
 \end{aligned}                                                             \tag{E8}
\]
特に第2式の負の和の絶対値は \(\sum_i\alpha_i u_i\) 以上、\((1+A)\sum_i\alpha_i u_i\) 以下。

### 重みの微分

\(\lambda_i\) の各経路の重みと位置を \(w,t\) と書き、質量0の枝も含めて微分する。根は重み1、位置1で不変、他では \(1-t\ge P\)。次の量を用いる。
\[
 U_i=\sum w|\dot t|,\qquad
 V_i=\sum (q_i+t)|\dot w|,\qquad
 Z_i=\sum w|\dot t+(1-t)\dot q_i|.
\]
根から逆に一段たどる。\(a=a_i,\ q=q_{i-1},\ s=1-t\) とする。二つの子は位置 \(T=t+as,\ y=as\)、重み \(w,\ w c\)、\(c=u_i t/(1+u_i s)\) である。変位 \(\xi=\dot t+s\dot q_i\) はそれぞれ
\[
       (1-a)\xi+a s\dot a,\qquad -a\xi+\dot q+(1+a)s\dot a
\]
となる。非根なら \(c\le\delta_i t/P\)、根は \(\xi=0\)。さらに \(cq\le at,\ cs\le t\)、\(a H_i\le A\) なので
\[
 Z_{i-1}\le (1+O(a))Z_i+O(aD_i+|\dot a_i|).
\]
実際、第1枝の誤差の和は \(a|\dot a|H_i\)、第2枝の誤差は \((aD_i+2|\dot a|)(1+J_i)\) 以下。この式を \(Z_m=0\) から足すと
\[
      Z_i=O(b),\qquad U_i\le O(b)+q_i D_{i+1} H_i .
\]
\(q_i H_i\le A\) より \(\sum_i a_i U_i=O(Ab)\)。また
\[
 \sum_i a_i D_{i+1} H_i
 \le (1+A)\sum_j u_j\sum_{i<j}a_iD_{i+1}
 \le (1+A)\sum_j u_j p_{j-1}(D_j+1)=O(A).
\]
2番目の不等式は \(D_{i+1}-D_j=\sum_{i<l<j}\alpha_l\delta_l\) の和を交換して \(p_{l-1}\delta_l\le a_l\) を使った。最後は \(u_j p_{j-1}\le a_j,\ b\le3A\) である。

重みの変化には \((q+T)+c(q+y)=q_i+t\) を使う。
\[
 \dot c=\frac{-\alpha_i u_i t+u_i(1+u_i)\dot t}{(1+u_i s)^2},\qquad
 (q+y)|\dot c|\le a\alpha_i t+(a/P)|\dot t| .
\]
根では \(\dot t=0\) なので同じ上界。従って
\(V_{i-1}\le V_i+a\alpha_i(1+J_i)+(a/P)U_i\) から \(V_i=O(b)\)。

ここまでで \(|\dot J_i|\le U_i+V_i\)。\(G=\sum a_i(1+J_i)\) と \(J_i\le A\) から (E8) の第1式が従う。\(H=\sum_i\lambda_i(c)\) の微分で \(\dot u_i\) の項を残す。根以外では \(|c|\le \delta_i t/P,\ |\partial_t c|\le \delta_i/P^2\)。接尾が動くのは \(i<j_0\) だけなので誤差は
\[
 O\left(\sum_{i<j_0}\delta_i(U_i+V_i)\right)
 =O\left(bL_{j_0-1}+\sum_i a_iD_{i+1} H_i\right).
\]
これで第2式も出る。単に \(\dot t\) の絶対値を伝播すると、動かさない後半部が大きな質量を持つ場合にこの評価を失う。\(Z_i\) の導入により \(q_i\) の移動分を除いた。

## 5　小さな総幅

\(A\to0\) とする。ここでは \(d\asymp A(r+A)\) が正係数の展開から従う。まず全てを拡大する方向 \(\beta=1,\ \alpha_i=0\) を使う。(E8) で \(\dot G/G=1+O(A),\ \dot H=O(H)\) （\(A\le QL\)）。\(\dot C/C=r/(1+r)+O(A)\) であり、\(\dot d=O(d)\)。後者は \(P^{-1}=1+A+O(A^2),\ \sum a_i/(1-a_i)=A+O(A^2)\) を使って一次項を相殺すればよい。もし部分列上で \(dH/C\to0\) なら
\[
                    \dot E=-1/(1+r)+o(1)
\]
となり (E2) に反する。よって \(dH/C\) は0から離れる。\(H\le A/r\) より \(r=O(A^3)\)、従って \(L\to\infty\)。

次に \(\beta=0,\ \alpha_i=1\) で全ての相対幅を縮める。このとき \(\dot Q=0,\ \dot A=-r\sum\delta_i\) だから \(|\dot A|\le r\log(Q/r)=o(A)\)。よって \(\dot G/G=o(1)\)。(E8) と (E3) から \(\dot H/H\le-1+o(1)\)。また \(\dot C=\dot d\) であり
\[
 \begin{aligned}
 \dot C/C
  &= \dot r/(1+r)-\dot r+\sum_i a_i^2(D_i-1)/(1-a_i)\\
  &\le \sum_i a_i^2\log(Q/q_i)/(1-A)
   \le AQ/(\mathrm e(1-A)).
 \end{aligned}
\]
\(D_i-1\le\sum_{l>i}\delta_l\le\log(Q/q_i)\)、\(a_i\le q_i,\ y\log(1/y)\le1/\mathrm e\) を使った。\(d\ge A^2/2\) と \(r=O(A^3)\) により \(\dot d/d\le2/\mathrm e+o(1)<1\)。\(\dot C/C\le o(1)\) で、\(dH/(C+dH)\) は正の下限を持つ。従って \(\dot E\) に負の上限があり矛盾した。

## 6　小さな \(r\)

いま \(A\) は上下から正の定数で抑えられる。\(r\to0\) とすれば \(L\ge\log(Q/r)\to\infty\)。\(r L\le A\) なので \(\varepsilon=L^{-1/2}\) として \(r<\varepsilon<Q\) としてよい。\(q_j\ge\varepsilon\) となる最初の \(j\) を取る。\(L-L_j\le A/\varepsilon=o(L)\)。二つの場合を扱う。

* 部分列上で \(L_{j-1}/L\) に正の下限があるなら、\(\beta=0,\ \alpha_i=\mathbf1_{i<j}\) とする。\(b\le2p_{j-1}=o(1)\)。\(\dot Q=0,\ \dot r\le p_{j-1}\) なので \(\dot C,\dot d,\dot G\) は全て \(o(1)\)。(E8) より \(\dot H\le -L_{j-1}+o(L)\) である。
* そうでなければ \(L_{j-1}=o(L),\ u_j/L\to1\) としてよい。\(\beta=0,\ \alpha_i=\mathbf1_{i=j}\) とする。全体で \(b=O(1)\) でも、実際には \(\dot r\le r,\ \sum_{i<j}|\dot a_i|\le p_{j-1}\)、\(|\dot a_j|=a_j(1-\delta_j)\le q_{j-1}\) なので \(\dot C,\dot d=o(1)\)。(E8) の第2式から \(\dot H\le-u_j+o(L)\)。\(\dot G\) については次の改良を使う。\(J_i\) は \(i\ge j\) で動かず、\(V_i=O(1),\ U_i\le O(1)+q_i D_{i+1}H_i=O(1)\) である。この方向では \(D_i\le1\) だからである。従って \(\sum_{i<j}a_i|\dot J_i|=O(p_{j-1})=o(1)\)、ゆえに \(\dot G=o(1)\)。

どちらも \(L\le H\le(1+A)L\)、\(d\ge A^2/2\) なので \(\dot E\) に真に負の上限を得る。これで矛盾。以上で \(r,A\) の上下限と幅の上限を得た。\(P\) の下限、\(H\le A/r,\ G\ge A\) により \(f\) も有界である。補題17a が示された。
