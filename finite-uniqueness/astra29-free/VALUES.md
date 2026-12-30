# 最適値と座標の誤差保証

[MODEL](MODEL.md) に従って $k=m+1$ とし、$K_m^*$ を $m$ 段の最小オッズ、$\gamma_{m+1}^*=K_m^*/(1+K_m^*)$ とする。添字の違いに注意されたい。一般の売り手・買い手での値として読む場合は [README](README.md) の帰着を使う。

## 1. 曲率からの事後評価

[FINITE](FINITE.md) と [LARGE](LARGE.md) の両方で、検査した領域の内部で、許容する全ての $\kappa$ に対し
$$
 T_\kappa''>\chi(\rho^2+Y^2+\sum w_i^2),\qquad \chi=1/256
$$
が非零方向で成立する。$x=(r,a_1,\ldots,a_m)$、$Y$ は $Q=r+\sum a_i$ の変分である。真の最小点を $x_*$ とし、同じ凸領域内に試験点 $x_0$ を選ぶ。$K_0=K(x_0)$ が上記の $\kappa$ の範囲内であることを別に確認する。
$$
 g=\nabla_{r,a} T_{K_0}(x_0)
$$
を求める。この微分では $K_0$ を固定する。$T_{K_0}(x_0)=0$、$T_{K_0}(x_*)=G_*(K_m^*-K_0)\le0$ であり、線分上で積分して
$$
 \begin{aligned}
 D^2&=\|x_0-x_*\|^2+(Q(x_0)-Q(x_*))^2,\\
 -\|g\|D+\chi D^2/2&\le T_{K_0}(x_*)\le0,\\
 D&\le 2\|g\|/\chi,\qquad
 0\le K_0-K_m^*\le\|g\|^2/(2\chi A_{\min}).
 \end{aligned}\tag{50}
$$
最後は平方を完成し $G_*\ge A_*\ge A_{\min}>0$ を使う。従って試験点を作るアルゴリズムの収束や、その近似勾配の精度を仮定する必要はない。

extras/centers.cpp はまず先頭の概略計算と有限次数のモーメント法で試験点を選び、16 進形式の binary64 数で返す。次に同じ実行ファイルを引数なしで呼び出し、座標を読み込んで順序と凸領域への包含を検査し、$m<200$ では (50) の曲率の検査もやり直す。$m\ge200$ は (38) への包含と一様評価を使う。表の再現には replay.py の検査した領域を用いる。

## 2. 値と勾配の独立な計算法

extras/fixed.py は入力の 2 進有理数を読み込んだ後、任意精度整数だけを使う。小数部を 224 ビットに固定し、下端は床、上端は天井に丸める。全ての加減乗除は区間で行う。整数平方根による半径には最後に 1 単位を加える。

右から左へ (2) を伝える。$v_j=\mu_i^n t^j,\ 0\le j\le N$、$T_i=1-P_m/P_i$ とおく。各段の $q,a,z,\alpha=a/z$ について
$$
 J_j=\mu_i^n\frac{t^{j+1}}{1-\alpha t},\qquad
 J_N\in[0,v_0T_i^{N+1}/(1-\alpha T_i)],\qquad
 J_j=v_{j+1}+\alpha J_{j+1}\quad(j<N).
$$
非根のモーメントは
$$
 \begin{aligned}
 B_n&=\sum_{j=0}^n\binom nj a^{n-j}(1-a)^j v_j,\quad
 H_n=\sum_{j=0}^n(-1)^j\binom nj J_j,\\
 v_n^-&=B_n+\alpha a^n H_n+\mathbf 1_{\{n=0\}}a/q .
 \end{aligned}
$$
$G$ には $a(1+v_1)$ を足す。$\mu_m^n$ は零測度、最終の $h=1+\mu_0^n1$ と $K_0=(S+dh)/G$ を使う。各段の $J_N$ を厳密な未知の実数と見ればこれは等式であり、無限級数を 0 に切っていない。

### 残りの実数の微分

入力座標 $r,a_1,\ldots,a_m$ の一つに関する微分を $\partial$ とする。各原子ごとに $|\partial t|\le1$ である。実際、$t\mapsto a+(1-a)t$ と $t\mapsto a(1-t)$ の引数の係数は絶対値で 1 以下であり、自分の段で $a$ を動かすときには入力 $t$ はそれに依存しない。$\partial q,\partial a$ は 0 または 1 なので $|\partial\alpha|\le1/z$。測度の原子の重みの微分の絶対値の和は
$$
 D_m=0,\qquad D_{i-1}=(1+a/q)D_i+(1+v_0)(az+q+a)/q^2
$$
で押さえられる。倍率 $at/(q+a(1-t))$ は $a/q$ 以下、$t,a,q$ に関する各微分の絶対値は $az/q^2,1/q,a/q^2$ 以下だからである。このため $U=1-\alpha T_i$ として
$$
 |\partial J_N|\le D_i T_i^{N+1}/U+
 v_0 T_i^N(N+1+T_i^2/z)/U^2 .
$$
これは $J_N$ の**全微分**の上限である。上界 $T_i$ の微分は不要である。

### 左から右への微分の伝播

未知の $J_N$ をいったん独立にして上の計算を逆順に微分する。$\lambda$ の初期値は $d e_0$。$f=\lambda\cdot v^-$ とすると、各段で $\partial_v f-\kappa a e_1$ が次の $\lambda$、$\partial_a f-\kappa(1+v_1)$ と $\partial_q f$ をそれぞれ $p_i,c_i'$ とする。$\kappa=K_0$ である。ここでは $q,a$ を別変数とし、$\alpha$ は両方に依存する。特に $n\ge1$ では $\partial_a B_n=n(B_{n-1}-B_n)/(1-a)$。$J_j$ の随伴は $j=0$ から順に $v_{j+1},\alpha,J_{j+1}$ に伝える。各段で最後に得た $J_N$ の係数の絶対値上限と直前の $|\partial J_N|$ の上限との積の総和を $E_*$ とする。最後に $S,d,q$ の依存を戻し
$$
 \begin{aligned}
 g_r&\in 1-h+\frac{Ch}{1+r}+\sum_i c_i'+[-E_*,E_*],\\
 g_{a_i}&\in 1-h+\frac{Ch}{1-a_i}+p_i+\sum_{j>i}c_j'+[-E_*,E_*].
 \end{aligned}
$$
この全計算の演算回数は $O(mN^2)$、保存量は $O(mN+N^2)$。tests/test_values.py は有理数による全木と比べ、$N=2,9,23$ でこの導関数を含む区間を照合する。

## 3. 出力の読み方

[values.tsv](results/values.tsv) の 1 行はゼロ費用を含む支持点数 $k$ に対応する。K_lo, K_hi は最小オッズ、welfare_lo, welfare_hi はその厚生比の両側の保証である。10 進小数への変換でも下限は下向き、上限は上向きに丸めた。r_trial, a1_trial, am_trial は計算に使った試験点の概数であり、区間の端点ではない。binary64 に読み直せば元の値に戻る。euclidean_radius は (50) の $D$ の上界である。試験点の 10 進表示自体と比較するときは各座標にさらに $10^{-16}$ の余裕を取ればよい。N は整数演算でのモーメントの次数。

[values-centers.txt](results/values-centers.txt) は $k=8,\ldots,201,250,500,1000,2000,4000,4001$ の各行に $m,r,a_1,\ldots,a_m$ を収める。$m$ は 10 進整数、残りは正確な 16 進浮動小数点数。それ以外も .build/centers に **$m$** を渡せば再生成できる。同じ $m$ でも環境で近似点が変われば、対応する半径も再計算すること。

~~~sh
./compile.sh centers
python3 -B extras/atlas.py --one 13
python3 -B extras/atlas.py --first 8 --last 4001 --jobs 2
python3 -B extras/atlas.py --inspect
~~~
最初の 2 行は 1 件の計算、3 行目は一覧を新しく作り、4 行目は保存した表から差分の符号だけを検査する。途中で止まった同一版の計算の再開には --skip-completed が使える。小さい範囲を試すときは --name に別の出力名を指定する。

## 4. 差分

$z_k$ が $\gamma_k^*$ または $K_{k-1}^*$ のとき、$(-1)^j\Delta^j z_k=\sum_{i=0}^j(-1)^i\binom ji z_{k+i}$ である。下限の計算では偶数項に表の下端、奇数項に上端を使う。全ての表示小数を **有理数** として計算する。検査対象はその差分を作るのに必要な行が全て入る範囲に限る。小さいが正の数と、区間が 0 をまたぐ場合を区別する。
