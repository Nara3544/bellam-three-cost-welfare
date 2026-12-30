# 同利潤を崩したときの定数付き下限

[STABILITY](STABILITY.md) の (78) を、一般帰着での 3,063,513 区画の変分の再利用とは別に、最適階段での直接の不等式で強める。ここでは (73) の $K_*$ を $\kappa$ と書き、$b=0,\ z=0,\ x=x_*$ での微分を取る。正の段を第 $j$ 順位で切ったとき
$$
 p=\sum_{i\le j}a_i,\qquad L=\sum_{i>j}a_i,\qquad x=r+p,\qquad 1\le j<m
$$
とする。この文書の $x$ は切った位置を指す。$A=p+L,\ Q=r+A$。$p,L$ は最適階段での値である。

**定理。** 全ての $k=m+1\ge8$、全ての切り方に
$$
 \boxed{\quad \frac{pL}{2}<\partial_{z_{j+1}}K(x_*,0,0)< 2^{17}pL\quad} .\tag{79a}
$$
定数は最適化していない。重み $pL$ への比例は切る位置が端に近いときにも有効である。従って同じ大きさの利潤差でも、中央と端では一次の影響が変わる。

## 1. 二つの式による下限

[FRONT](general/FRONT.md) の単位で $C=(1+r)/P_m,\ d=C-1-Q,\ h=1+H,\ G=C\sum_{v\ne1}w_v E(v)$ と置く。$H$ は非根節点の重みの和。$U_j,N_i$ も FRONT に従い、$N_i$ は費用 $c_i$ でのスコアであり、$N_0=\kappa-d/r$ は $s_0$ でのスコアとする。

比較係数 $\kappa$ を動かさず、根のスコアから $C$ を引いた量を $\mathcal F=G(\kappa-K)$ とする。次の三つの量が等しい。
$$
 \begin{aligned}
 F&=G\,\partial_{z_{j+1}}K(x_*,0,0)\\
  &=\partial_\epsilon\mathcal F
       \quad(y_i=1+\epsilon\text{ for }i>j)\\
  &=\partial_\epsilon\mathcal F
       \quad(y_i=1-\epsilon\text{ for }i\le j).
 \end{aligned}\tag{79b}
$$
動かさない $y_i$ は 1 である。最初の等式は $z_{j+1}$ の定義、次の等式は全ての $y_i$ の一律の伸縮に対する停留性による。[STABILITY §5](STABILITY.md) の通り、同利潤の境界では $\epsilon<0$ から微分できる。微小量と符号が逆になることに注意する。両式で求めるのは $\epsilon$ の係数である。$F=0$ は仮定しない。

### 前半を動かす式

$\mathcal L_i,W_i$ は [FRONT §5](general/FRONT.md) と同じで、特に $W_i=h_i-1$。$N=N_j$ として
$$
 n_-=\kappa-d/x,\qquad n_+=\min\{\kappa+1,n_-/(1-p^2/(2x))\}
$$
と置くと、(F10) より $0<n_-\le N\le n_+$。前半の微分は (F13) の和である。根のスコア微分について FRONT §8.2 の $a_i p_i(1)\ge N_i-N_{i-1}$ を $i=1$ を含めて足す。低い親では $p_i(v)\ge0,\ n(v)\ge n_i(v)$ なので
$$
 F\ge N-N_0-p(n_++H)-\kappa\sum_{i\le j}a_i W_i .
$$
$H-W_i$ は少なくとも順位 1 から $i$ までの直接の子の重みの和である。従って
$$
 pH-\sum_{i\le j}a_i W_i\ge \sum_{l\le j}a_l\frac{x-q_{l-1}}{q_{l-1}}
 \ge x\log(x/r)-p\ge\frac{p^2}{2r+p}.
$$
最後は $\log(1+t)\ge2t/(2+t)$ による。よって
$$
 \frac Fp\ge\frac d{rx}-n_+-(1+\kappa)H+\frac{\kappa p}{2r+p}
 =:B_{\rm pre}. \tag{79c}
$$

### 後半を動かす式

$P=P_j,\ W=W_j,\ e=L-xW$ とする。(F12) の微分を等号 0 とする前の式は
$$
 F=L(\bar n+H)-\sum_{\mathcal L_j}w_v
   [(1+x)(\kappa-n(v))+U_j(t)+(1-t)U_j'(t)] .
$$
ここで $t=\ell_j(v)$ は親ごとの局所座標、$\bar n$ は後半の根の子のスコアの $a_i$ 加重平均である。同式の上界と強い場合の上界により、和は $W(\kappa-PN)$ 以下、$N\ge1$ なら $(W-e)(\kappa-PN)$ 以下である。$P\ge1-p$、$\bar n\ge\max(n_-,C/A)$ を使う。
$$
 \begin{aligned}
 R&\ge W/L,\qquad
 R_*=
 \begin{cases}
 \min(R,(1+x)R-1)& n_-\ge1,\\
 R& \text{その他},
 \end{cases}\\
 F/L&\ge \max(n_-,C/A)+H-(\kappa-(1-p)n_-)_+ R_*
 =:B_{\rm post} .
 \end{aligned}\tag{79d}
$$
$R$ には常に $1/x$ が使える。$W-e=(1+x)W-L$ なので $R_*$ は非負である。

## 2. 検査の範囲

[slopes.cpp](stability/slopes.cpp) の lower は (79c),(79d) を同時に計算し、$\max(B_{\rm pre},B_{\rm post})>1/4$ を要求する。テストする片方の式を先に選ぶ必要はない。

- $7\le m\le199$ では [FINITE](FINITE.md) の同じ最終領域を使う。$W=h_j-1$ を (4) と (28)〜(30) により囲った値から $W/L$ も得られる。$L$ の区間下限が正の場合のみその除算を使う。19,686 個の全ての切り方で通り、最大を取った下限の最小は $.317$ より大きかった。
- $m\ge200$ では [LARGE](LARGE.md) の (38) に $t=p/A\in[0,1]$ を加えた 3 変数だけで検査する。連続関数を $H_c(q)$ と書き $e_*=1+A(Q-rH_c(r))$、$B=.00256,\ b_m=.01124$ を用いる。(39) により $H_c(r)-1\le H\le H_c(r)-1+e_*B/(rQ)$ である。$W$ には同じ段ごとの誤差上限を $j$ の後だけ使い
$$
 W\le H_c(x)-1+ e_*\sum_{i>j}\frac{a_i^2}{q_{i-1}q_i}
 \le H_c(x)-1+ e_* b_m\frac{L}{xQ}
$$
を使う。$L$ が 0 を含めば $1/x$ だけを使ってよい。$d$ には $d_c$ の $r,Q$ に対する単調性と (38) 以下の $X$ の上限を用いる。開始領域を閉区間の二分で覆い、117 節点、斜めの帯の外の 7 区画、合格の 52 区画で終了した。下限の最小は $.254$ より大きい。

よって $F>\min(p,L)/4$。一方 (5),(9),(16) から $1/4\le G\le A+A^2/4<3/4$、$A<2/3$。従って $F/G>\min(p,L)/3>pL/2$。

## 3. 上限と局所的な厚生比

(F13) の前半各係数 $F_i^{\rm var}$ は切り方に依存しない。全体を足せば一律の伸縮だから 0 となる。$q\ge r\ge.04$、$0\le R_{i-1}(v)\le\kappa q$ は [ORDER](ORDER.md) によるので、スコア微分 $p_i(v)\le\kappa/r<126$。全スコアは 0 と 6 の間、$H\le A/r<17$。従って (F13) の各係数の絶対値は $3000$ 未満である。前半を足すことも後半を足して符号を替えることもできるから
$$
 |\partial_{z_{j+1}}K|\le 12000\min(p,L)
    \le 96000 pL<2^{17}pL.
$$
最後から二つ目には $A\ge1/4$ を使った。

売り手座標を [STABILITY](STABILITY.md) に戻す。$\|u\|_Q^2=\|u\|_2^2+(\sum_i u_i)^2$ とし、$u$ の 0 番目の成分 $r$ も和に含める。固定した $k$ ごとに十分小さな近傍で、**右辺の係数を $k$ に依存させず**
$$
 \gamma(\xi)-\gamma_*
 \ \ge\ \frac1{36}\left(
 b+\frac14\sum_{j=1}^{m-1}p_j(A_*-p_j)z_{j+1}
     +\frac{\|x-x_*\|_Q^2}{512}
 \right).\tag{79e}
$$
$p_j,A_*$ は最適点のハザード和。実際 (73) の $b$ 係数は最適点で $Ch/G>1$、(79a) の係数は連続性により半分を取れる。階段方向の $K$ のヘッセ行列は最適点で $T_\kappa''/G$ なので、$G<3/4$ と主定理の曲率から近傍でも $\|\cdot\|_Q^2/256$ 以上にできる。$K<5$ なので変換の導関数は $1/36$ 以上である。近傍の大きさ自体の一様性も、(69) の定数の一様性もこの結論からは仮定しない。

## 4. 再計算

~~~sh
./stability/replay.sh
~~~

[区間検査](results/slopes.log) に加え、[test.py](stability/test.py) は同利潤で重み 0 の道を残した隣接閾値の再帰を二重数で微分する。81 通りの境界で (F12),(F13) の微分と一律の伸縮の式を有理数で照合した。また 8 点売り手について同利潤が少なくとも一つ残る全 63 パターンで、実際の提示比較から作った木の節点、重み、オッズと (76) の個数を [照合](results/stability-tests.log) した。この有限テストは式の実装照合で、全称の証明は §1〜3 と [STABILITY](STABILITY.md) による。

