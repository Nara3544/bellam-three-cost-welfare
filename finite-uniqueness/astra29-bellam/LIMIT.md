# 極限の二変数問題と、任意の細かい階段の誤差

この補題は [大域的な安定性](STABILITY.md) に使う。[主証明](PROOF.md) の一意性には極限の議論を使わない。\(\gamma_\infty\) はこの文書では有限点数の保証の極限を指す。無限支持の最悪の分布に関する主張をここで仮定しない。

## 1　連続比較

\(z=(r,a_1,\ldots,a_m)\in\Omega_m,\ A=\sum a_i,\ Q=r+A,\ q_i=r+\sum_{j\le i}a_j\)。二変数を \(\theta=(r,A)\) とする。[SCALAR.md](SCALAR.md) §3 の関数
\[
 H_c(s)=\int_s^Q e^{s-y}((1+Q)/y-1)\,dy,\quad
 h(s)=1+H_c(s),\quad E_c(s)=Q-sh(s),\quad Z_c=H_c-E_c
\]
を使う。比較値は
\[
 \begin{aligned}
 C_c&=(1+r)e^A,\quad d_c=C_c-1-Q,\\
 G_c&=A+\int_r^Q E_c(s)ds
      =(r-1)H_c(r)+(1+Q)\log(Q/r)-A,\\
 K_c(\theta)&=(1+Q+d_c h(r))/G_c .
 \end{aligned}                                                               \tag{L1}
\]
\(G_c\) の第2式は \(H_c'=h-(1+Q)/s\) を用いた部分積分による。\(E_c\ge0,\ Z_c\ge0,\ G_c\ge A\)。

実の \(r,A>0\) の任意の固定コンパクト部分で \(\mu=\max_i a_i\to0,\ S_2=\sum a_i^2\) とする。[SCALAR.md](SCALAR.md) (5)–(7) から \(H_i-H_c(q_i)=O(S_2)\) が一様に成立する。\(Q>1\) でも絶対値の評価には同じ式を使え、\(t\le1,\ E_i\le A,\ H_i\le A/r\) で十分である。\(G=\sum_i a_i(1+E_i)\) は \(G_c+O(S_2)\)、\(C=C_c+O(S_2)\) だから \(\mathcal K=K_c+O(S_2)\)。よって \(\mathcal K\) に対する [BASE.md](BASE.md) (B3) と [SCALAR.md](SCALAR.md) (3) の幅に依らない評価は、等幅分割を細かくして \(G_c\) にも適用できる。

\(K_m=\min_{\Omega_m}\mathcal K\) は狭義に減少し、極限を \(K_\infty\) とする。上からの等幅近似により、全ての \(\theta\) で \(K_c(\theta)\ge K_\infty\)。逆に [定理2](WIDTH.md) と [一括証明](TAIL.md) の最小点の包から、\(r,A\) は正のコンパクト範囲にあり、\(\mu\le4/(5m)\)。任意の極限点が \(K_c=K_\infty\) を達成する。さらに [192段の試験](logs/uniform.txt) より \(K_\infty<4.06\)。

## 2　停留点でない候補も含む大域的な制約

\(\mathcal K\le203/50\) なら
\[
                         r>.005,\qquad Q<.98 .                               \tag{L2}
\]
\(K_c\le203/50\) でも同じである。この段階で \(d<Kr\) や幅の順序は用いない。

実際 \(C_c\le(203/50)(A+A^2/4)\) より \(1/5<A<4,\ r<32\)。\(A\ge4\) については \(e^A/(A+A^2/4)\) が増加する。\(u=G-A\) と書くと
\[
 0\le u\le J(A,r):=\frac12\int_0^A\frac{p^2}{r+p}\,dp,\quad
 H_0\ge\log(1+A/r)+u/Q .
\]
後者は第1世代の左長方形と、それ以降の利得の分母が \(Q\) 以下であることによる。両式は極限でも成立する。従って
\[
 C_c+d_c\log(1+A/r)-(203/50)A+(d_c/Q-203/50)u\le0                           \tag{L3}
\]
が必要である。[limit.cpp](limit.cpp) の feasible は \(r,A\) の箱ごとに、\(C_c,d_c\) の下限を左下端、対数の下限を \(A^-,r^+\)、\(u\) の上限を \(J(A^+,r^-)\) で取る。\(r^-=0\) なら \(J=(A^+)^2/4\) を使う。\(u\) の係数は \(d_c^-/Q^+-203/50\) 以上なので、一次式の下限の両端がともに正なら不可能。符号が定まらない箱は (L2) の内側と分かるまで二分する。初期箱は \([0,32]\times[.19,4]\)。[記録](logs/limit.txt) では1,657節点で済んだ。ログの \(r,A\) の範囲は各軸を別々に併合したもので、\(Q<.98\) は併合前の全ての箱で確認した。

(L2) では [SCALAR.md](SCALAR.md) (7) から \(H_i\ge H_c(q_i)\)、[FINITE.md](FINITE.md) §2 から \(G\le G_c\)。\(x=\sum\chi(a_i)\ge S_2/2\) を使うと
\[
 \mathcal K\ge K_c(\theta)+\frac{C_c h(r)}{2G_c}S_2.                            \tag{L4}
\]
右辺の係数には正の一様な下限がある。これが、順序のない任意の近似階段を細かい分割へ導く手段である。

## 3　極限の最小点の一意性と非退化性

\(Q,r\) を独立座標とし、\(T=1+Q+d_ch(r)-K G_c,\ L=d_c+K(1-r),\ U_c(s)=K(s-1)+L e^{r-s}\) とおく。\(K\) は独立変数である。微分すると
\[
 \begin{aligned}
 -T_r&= h(r)e^A r-(1+Q-rh(r))(K-d_c/r),\\
 T_Q-T/(1+Q)&=h(r)(C_c-1)+U_c(Q)/(Q(1+Q))-K .
 \end{aligned}                                                               \tag{L5}
\]
例えば \(h_r=h-(1+Q)/r,\ h_Q=(h+e^{-A}/Q)/(1+Q)\) である。(L5) の二つと \(T\) が0になるのが必要条件で、これは [end.hpp](end.hpp) の residual の第4変数以降を全て0としたものに一致する。

[limit.cpp](limit.cpp) の第2回は (L2) を含む \([.0049,1]\times[.19,1]\) から始める。(L3) を用い、さらに小箱では \(K=(1+Q+d_c h)/G_c\) と \(G_c\ge A\) を使い、\(K\le203/50\) に制限する。三式による除外・平均値の定理による収縮は [FINITE.md](FINITE.md) §2 と同じ。全生存箱を併合した後に同じ収縮を反復し、最後の凸な箱全体で \((r,A,K)\) に関する3行3列のヤコビ行列を区間で囲う。各要素がこの区間を動く全行列で行列式の下端が241を超えた。従って二つの零点があれば、線分上のヤコビ行列の平均を差ベクトルに掛けて0となり、差ベクトルは0である。存在は §1 から得た。単に収縮が成功したことを存在証明とはしない。

この零点を \((\theta_*,K_\infty)\) とする。\(T\) の第3変数の微分は \(-G_c<0\)、最初の二変数の微分は0である。従って (L5) の最初の二変数に関するヤコビ行列も正則。座標変換は正則で、(L5) から \(T\) の二変数ヘッセ行列は正則、従って \(K_c\) のヘッセ行列も正則である。最小点なので後者は正定値である。

## 4　最適化前の一次誤差

\(\theta_*\) の近くで、任意の順序の実の階段について
\[
 \mathcal K=K_c+\sum_i a_i^2\,B_\theta(q_{i-1})+O(\mu S_2),                       \tag{L6}
\]
が一様に成り立つ。係数の明示式は
\[
 \begin{aligned}
 T_c(s)&=2\int_s^Q e^{-2(v-s)}E_c(v)\,dv,\\
 \psi(s)&=\{1-Q+(1+Q)s-s^2h(s)\}/2+T_c(s),\\
 B_\theta(s)&=\big[C_c h(r)/2+\psi(s)U_c(s)/s^2+K_c Z_c(s)/2\big]/G_c ,
 \end{aligned}                                                               \tag{L7}
\]
ここでは \(U_c\) に \(K=K_c\) を入れる。\(sh(s)\le Q,\ Q<1\) より \(\psi>0\)。また \(U_c=d_c e^{r-s}+K_c\int_r^s v e^{v-s}dv>0\)。従って係数は正の下限を持ち、端点を含めて滑らかである。

証明する。非根の二階モーメントを \(T_i\) とすれば [SCALAR.md](SCALAR.md) (5) より
\(T_{i-1}=(1-a_i)^2T_i+2a_i E_i+O(a_i^2)\)。
\(T_c'=2(T_c-E_c)\) と比較し、§1 の \(E_i=E_c(q_i)+O(S_2)\) を使って後ろから足すと一様に \(T_i=T_c(q_i)+O(S_2)\)。\(s=q_{i-1}\) で [SCALAR.md](SCALAR.md) (6) の各項を展開すれば
\[
 e_i=a_i^2\left(\frac{1-Q}{2s^2}+\frac{T_c(s)}{s^2}
          +\frac12((1+Q)/s-h(s))\right)+O(a_i^2\mu)
     =a_i^2\psi(s)/s^2+O(a_i^2\mu).
\]
全ての小区間で分母が正で0から離れており、\(S_2\le A\mu\) を使った。伝播の積は任意の部分に対して指数近似との絶対差が \(O(S_2)\) なので
\[
 \xi_i=\sum_{j>i}a_j^2e^{q_i-q_{j-1}}\psi(q_{j-1})/q_{j-1}^2+O(\mu S_2).
\]
次に [FINITE.md](FINITE.md) §2 の \(\Gamma=G_c-G\) の式で和を交換する。\(s=q_{j-1}\) として
\(\sum_{i<j}a_i q_i e^{q_i-s}=\int_r^s v e^{v-s}dv+O(S_2)\)、
\(\int_0^{a_i}tZ_c(q_{i-1}+t)dt=a_i^2Z_c(q_{i-1})/2+O(a_i^3)\)。
一方 \(d=d_c+C_c S_2/2+O(\mu S_2)\)。比の分子の差は \(C_c h(r)S_2/2+d_c\xi_0+O(\mu S_2)\)。これらを合わせると (L6) が出る。

## 5　係数を定数にする座標と数値検算

\(I_\theta=\int_r^Q\sqrt{B_\theta(s)}ds\) とし
\[
 b_i=I_\theta^{-1}\int_{q_{i-1}}^{q_i}\sqrt{B_\theta(s)}ds,\quad
 \sum b_i=1,\qquad V=\sum_i(b_i-1/m)^2 .
\]
\(a_i,b_i\) は上下から定数倍の範囲にあり、(L6) から
\[
                 \mathcal K=K_c+I_\theta^2(1/m+V)+O(\mu S_2).                  \tag{L8}
\]
価格上で等負荷を使う先行手法は [EVENTUAL-UNIQUENESS](../bellam-three-cost-welfare/continuous/rate/EVENTUAL-UNIQUENESS.md) にある。(L6) の係数はここでは累積幅 \(s\) のモーメントから直接導いた。

[limit.cpp](limit.cpp) の density は \(h,T_c,U_c\) を使う。
\[
 \begin{split}
 T_c(s)={}&-2(1+s)H_c(s)+2(Q-s)-1+e^{2(s-Q)}\\
          &+2(1+Q)e^{2s}(\log(Q/s)+S(2Q)-S(2s)).
 \end{split}
\]
これは \(T_c(Q)=0,\ T_c'=2(T_c-E_c)\) で確認できる。\(S\) は [ARITHMETIC.md](ARITHMETIC.md) §3 の級数。\(h'=h-(1+Q)/s,\ U_c'=K_c s-U_c\) と上の微分方程式から、引数 \(s\) に関する4次までの微分を階乗で割った係数を計算する。平方根 \(f=\sqrt{B_\theta}\) には \(f^2=B_\theta\) の係数比較を用いる。各区間の長さ \(\Delta=A/2048\)、中点を \(y\) とし、その積分を
\[
 \Delta\big[f(y)+\Delta^2 f_2(y)/12+\Delta^4[f_4]/80\big]
\]
に囲う。ここで \(f_j=f^{(j)}/j!\)、最後の項は区間全域での包である。これは3次テイラー多項式と4次の積分誤差の評価であり、微分の近似差分は使わない。

[記録](logs/limit.txt) の外向きの表示から
\[
 \begin{aligned}
 .0678725052&<r_*<.0678725053,& .5724882349&<A_*<.5724882351,\\
 4.0378781720&<K_\infty<4.0378781721,&
 .80150373513&<\gamma_\infty=K_\infty/(1+K_\infty)<.80150373514,\\
 3.569646116&<I_{\theta_*}^2<3.569646117,&
 .1406467954&< I_{\theta_*}^2/(1+K_\infty)^2<.1406467956 .
 \end{aligned}
\]
これらは [先行のより狭い係数評価](../bellam-three-cost-welfare/continuous/rate/README.md) と整合する。一次補正を最小値へ移す議論は [STABILITY.md](STABILITY.md) §3 で行う。
