# 階段族と状態方程式

## 主張の範囲

費用支持点数をゼロ込みで $k=m+1$ とする。ここで最小化するのは真の閾値木の厚生比をオッズに直した $K$ である。階段族の中では $m\ge7$ で最小点はただ一つで、その点でヘッセ行列は正定値、というのが本稿の計算機援用定理である。一般の独立な売り手と買い手の問題への適用は [README §2](README.md) に示す。

既存の [TRUE-RADIAL](../bellam-three-cost-welfare/continuous/rate/TRUE-RADIAL.md) の記法を少し変える。$a_i\in(0,1)$ は正費用のハザード、$r>0$、$P_i=\prod_{j\le i}(1-a_j)$、$P_0=1$ とする。最高の買い手価値を 1 にしたときの費用と質量は
$$
 c_0=0,\quad f_0=P_m,\qquad
 c_i=1-P_i/(1+r),\quad f_i=P_m a_i/P_i.
$$
売り手費用の平均を $M_c$、$E(v)=\sum f_i(v-c_i)^+$ とする。閾値木は根の価値と重みを $(1,1)$ とし、親 $(u,w)$ の各 $0<c_i<u$ について
$$
 v=c_i-\frac{a_i}{1-a_i}(u-c_i),\qquad w_v=w f_i(u-c_i)/E(v)
$$
という子を作る。正規化した全重みが独立な買い手の分布になる。売り手は同額で受諾し、買い手は同利潤なら受諾確率の小さい方を選び、利潤 0 では不参加とする。この組の最良留保価格での厚生比は $B/(B+L)$、$B=1+M_c\sum_{v\ne1}w_v$、$L=\sum_{v\ne1}w_v E(v)$ である。留保価格との対応は [BUYER §§2,4](BUYER.md) の閾値と測度の釣合いから従う。任意の正の階段についても同じ子の定義で $\mu=\eta$ となり、$R=c_m$ で損失が最小になる。以下の最小化自体には、右の和で定義した $K=B/L$ だけを使う。

## 1. 逐次作用素

$$
 p_i=\sum_{j\le i}a_j,\quad A=p_m,\quad q_i=r+p_i,\quad Q=q_m,\quad S=1+Q,
 \quad C=\frac{1+r}{P_m},\quad d=C-S.
$$
段 $i$ では $q=q_{i-1}, a=a_i,z=q+a=q_i$ と略す。比較オッズ $\kappa$ を固定して
$$
 U_0(t)=-d,\qquad
 U_i(t)=U_{i-1}(t+v)+a t N_{i-1}(v),\quad
 v=a(1-t),\quad N_{i-1}(v)=\kappa+\frac{U_{i-1}(v)}{q+v}.
 \tag{1}
$$
とおく。$0\le t\le1$。これは [LAST-SPLIT](../bellam-three-cost-welfare/continuous/rate/LAST-SPLIT.md) の有限再帰の書き換えで、打切りはない。

実際、$u=1-b/(1+r)$ から第 $i$ 段以下の子を調べるとき $t=1-b/P_i$ とする。この段を飛ばせば $t$ は $t+v$ に、辺を下れば $v$ になる。$\sum_{j\le i}a_j/P_j=1/P_i-1$ から、この辺の $Cf_i(u-c_i)=at$、子の $CE(\mathrm{child})=q+v$ である。重み倍率は $at/(q+v)$。また $CM_c=d$。

$\mu_i$ は第 $i$ 段より上の作用のうち $U_i$ に掛かる部分を最後の $t=1$ まで伝える正の線形汎関数である。具体的には
$$
 \mu_m=\delta_1,\qquad
 \mu_{i-1}f=\mu_i\left[f(t+v)+\frac{at}{q+v}f(v)\right].
 \tag{2}
$$
$\delta_1$ は毎段残る。他を $\mu_i^n=\mu_i-\delta_1$ と書く。この測度は $[0,T_i]$ に支持される。ここで $T_i=1-P_m/P_i\le Q-q_i$。$t\mapsto t+a(1-t)$ と $v\le a$ による帰納でよい。式 (2) は $q+t$ を $z+t$ に写す。従って
$$
 h_i=\mu_i1,\quad \mu_i t=S-q_i h_i,\quad
 M_i=\mu_i^n t=Q-q_i h_i,\qquad V_i=\mu_i^n t^2.
$$
根から全段を調べると
$$
 G=CL=\sum_i a_i(1+M_i),\qquad h_0=1+\sum_{v\ne1} w_v,
 \qquad T_\kappa=S-U_m(1)=S+d h_0-\kappa G=G(K-\kappa).
 \tag{3}
$$
よって最小値 $\kappa=\min K$ について $T_\kappa$ は全域非負、すべての最小点で 0 かつ勾配 0 である。

後の計算には次の正確な式を使う。$\alpha=a/z$、$s=1-t$、$u=q+v=z-at$ とする。
$$
\begin{aligned}
 h_{i-1}&=(1-a)h_i+S\alpha+\frac{a^2}{qz}
       +\alpha^2\mu_i^n\frac{t^2}{1-\alpha t},\\
 V_{i-1}&=a^2(h_i-1)+2a(1-a)M_i+(1-a)^2 V_i
       +a^3\mu_i^n\frac{t s^2}{u}.
\end{aligned} \tag{4}
$$
1 行目は $at/u=at/z+a^2t^2/(zu)$ を使う。根から分かれる子は $t=0$ である。

## 2. 極小点は内点であり、厳密に活性化する

ここでは $K\le91/20$ に限定して、既存の FAMILY-INTERIOR のうち必要な結論を簡単に示す。特に、最小点をより長い列に移すのに**先頭に小さい段を挿入する**。

式 (2) の根からの直接寄与により、任意の末尾で
$$
 h_i\ge1+\sum_{j>i}\frac{a_j}{q_{j-1}}
 \ge1+\log(Q/q_i)+\frac{\log^2(Q/q_i)}{2(m-i)}
 \quad(i<m).
$$
2 番目は $e^x-1\ge x+x^2/2$ と Cauchy による。従って $M_i\le Q-q_i-q_i\log(Q/q_i)$。右辺は $q_i$ に関して減少するので右端和と積分から
$$
 A\le G\le A+\frac12\left(\frac{A^2}{2}-rA+r^2\log(Q/r)\right)
 \le A+\frac{A^2}{4},\qquad d\ge A^2/2 .
 \tag{5}
$$

$C\le K G$ なので $A>.2,\ A<4,\ r<4$。実際 $e^A>A+A^2/4$、$A\ge4$ なら $e^A/(A+A^2/4)$ は増加し 4 で既に $91/20$ より大きい。$C$ の上限から各段は 1 から離れ、$d h_0$ の上限と対数下限から $r$ は 0 から離れる。$a_i=0$ は恒等写像で除去できるから、この閉包で最小点が取れる。7 段の許容点が $K<91/20$ であることは coarse.cpp で検算する。以後の段数でも、0 の段を補い極限を取れば同じ上界を使える。

必要な粗い評価は
$$
 A-r\log(1+A/r)<1. \tag{6}
$$
$A\le1$ なら自明。$A\ge1, r\le.001$ なら $h_0>7$、$d\ge 2A^2/3$ から (5) と $S+d h_0\le(91/20)G$ が矛盾する。残る $r\in[.001,4], A\in[1,4]$ は activation.cpp が二分する。$e^A$ の 9 次までの正項和、(5)、$h_0\ge1+\log(Q/r)$ だけで (6) の成立しない領域を除外する。

0 の段を削った最小点で、先頭の $a=a_1$ を $z=r+a$ 一定で変化させる。$C'=Cz/((1+r)(1-a))$、$h_0'=z\mu_1(t/(z-at)^2)$、$G'=1+M_1$ なので
$$
 \kappa(1+M_1)=\frac{C h_0 z}{(1+r)(1-a)}
                 +d z\mu_1\frac{t}{(z-at)^2}. \tag{7}
$$
$M_1<1$ は (6) から従う。もし $d\ge\kappa r$ なら、右辺第 2 項だけで左辺より大きい。根での差は少なくとも $\kappa a/r$、その他の差は $-\kappa a M_1/z$ 以上である。従って $d<\kappa r$。さらに
$$
 J_0=(\kappa-d/r)(1+M_0)-\frac{C h_0 r}{1+r}>0.\tag{8}
$$
実際 $M_0\ge M_1$ は (2) から従う。(7) を代入すると $J_0$ は
$$
 \frac{aC h_0}{1-a}+(\kappa-d/r)(M_0-M_1)
    +d\mu_1\left[t\left(\frac z{(z-at)^2}-\frac1r\right)\right]
$$
であり、最終項は $da(1/r^2-M_1/(rz))>0$ 以上である。

今、先頭に $b$ を補って半径を $r-b$ とする。$b=0$ での $T_\kappa$ の右微分は (7) と同じ計算で $-J_0<0$。閉包で段が余っていたら矛盾する。これで全最小点の内点性、活性化、および $m\ge7$ における最小値の狭義減少を得た。先頭挿入は $Q$ と、それまでのすべての $q_i$ を保つ。

## 3. 最初の有限な長方形

$d<\kappa r$ から $e^A<1+\kappa$、従って $A<1.8$。$r>A^2/(2\kappa)>.003$。coarse.cpp は $(r,A)\in[.003,4]\times[.2,1.8]$ を出発点に、(5)、$h_0$ の下限、$d<\kappa r$ を使って
$$
 .01\le r\le.38,\quad .25\le A\le1,\quad .33\le Q\le1.35
 \tag{9}
$$
を得る。7,8 段には $C\ge(1+r)e^A(1+A^2/(2m))$ も使い、9 段以上には 9 段の試験点の上界を使う。これ以降の全探索と無限範囲の議論の共通始点は (9) である。
