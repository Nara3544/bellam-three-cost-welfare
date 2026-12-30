# 全支持点数での最適階段の形

## 結果

[MODEL](MODEL.md) で定めた最小点を使う。正費用の間隔を測る出発点は最初の切替価格 $s_0=r/(1+r)$ である。**費用 0 の原子から第 1 費用までの距離はここに含めない。**
$$
 \Delta_1=c_1-s_0,\qquad \Delta_i=c_i-c_{i-1}\quad(i\ge2),\qquad
 \Delta_i=\frac{a_i P_{i-1}}{1+r}.
$$
既存の [MESH-SHAPE](../bellam-three-cost-welfare/continuous/rate/MESH-SHAPE.md) は十分大きい段数での結論を漸近展開から導いている。ここでは漸近展開を仮定せず、$m=k-1\ge7$ の**全域**で次を計算機援用で示す。

- 間隔は狭義凹な列である。最初は増加し、末尾は減少する。従って山は一つで、最大値を取るのは 1 項か隣り合う 2 項である。
- 正順位のハザード $a_i$ と売り手質量 $f_i$ は狭義増加する。一方、$\xi_i=a_i/q_{i-1}$ は狭義減少する。
- 具体的に、$q=q_{i-1},\ x=a_i,\ a=a_{i+1},\ b=a_{i+2}$ と書くと、該当する各添字で
$$
 \begin{aligned}
 .13&<m a_i<1.6,\\
 1/8&<q(1/x-1/a)<.931,\\
 .01\,a^3&<2a-\frac{x}{1-x}-(1-a)b<128\,a^3 .
 \end{aligned}\tag{45}
$$

例えば (16) から $P_m\ge e^{-1.15 A}>.47,\ P_m/(1+r)>.39$ である。第 3 行に $P_i/(1+r)$ を掛けると
$$
 8\cdot10^{-6}< m^3(2\Delta_{i+1}-\Delta_i-\Delta_{i+2})<525.
$$
同様に $a-x=xa\,q^{-1}q(1/x-1/a)$、$f_{i+1}-f_i=P_m(a-x+xa)/P_{i+1}$ から、両増分に $m^2$ を掛けたものは $10^{-3}$ と $65$ の間に入る。定数の最適化はしていない。

## 1. 短い列

$m=7,\ldots,499$ では [VALUES](VALUES.md) の勾配からの距離上限を使う。shape/short.py は全 493 列で (45)、$\xi_i$ の減少、両端の符号を再計算する。$q$ は中心の $r$ とそれより前の $a_j$ のそれぞれに距離上限を付けて和を取ればよい。$x,a,b\le1/8$ 上で右の第 3 行の中央の式の勾配ノルムは 3 未満、$(1-x)a-x$ の勾配ノルムは 2 未満である。従って中心の値に対する距離上限の 3 倍、2 倍の誤差でも検査できる。検査する 3 項組は 123743 個である。

## 2. 長い列の範囲と変数

$m\ge500$ とする。[LARGE](LARGE.md) の (38) を出発域にし、上限を 500 段での試験点に変え、$a_1\le A/500$ を入れて同じ必要条件を再検査する。shape/region.cpp は次を与える。
$$
 \begin{aligned}
 .0647&\le r\le .0715,& .6283&\le Q\le .6484,\\
 .06762&\le r-(Q-.64)/4\le .06945,&
 4.0378&\le\kappa\le4.0451,\\
 B_2&\le .001021,& a_m&\le .00437.
 \end{aligned}\tag{46}
$$
検査の境界の短い小数は [VERIFICATION](VERIFICATION.md) と同じく binary64 定数とする。後の比較で隣り合う 2 項を互いに近づけるときも (46) を保つ。特に $\kappa$ は元の最小値に固定する。

$$
 \epsilon=a/q,\quad L=q(1/x-1/a),\quad W=q(1/a-1/b),\qquad
 X=\frac{x}{q}=\frac{\epsilon}{1+\epsilon L},\quad
 Y=\frac{a}{q}=\epsilon,\quad Z=\frac{b}{q}=\frac{\epsilon}{1-\epsilon W}.
$$
2 段の場合は $b,W,Z$ を使わない。$L>q$ なら $(1-x)a>x$、逆も同様。3 段で $d_*=(W-L)/\epsilon$ と書けば、直接通分して
$$
 \frac{2a-x/(1-x)-(1-a)b}{a^3}
 =-\frac{d_*+(L-q)(2W-q)}
 {q^2(1+\epsilon(L-q))(1-\epsilon W)}. \tag{47}
$$
$\epsilon\le\xi_{i+1}(1+\xi_i)$ であり、(46) と [LARGE](LARGE.md) §2 による $\xi_i\le.029$ を使うと $\epsilon<1/32$。以下の局所展開は $0\le L,W\le1$ のときに使う。$L$ の初期上限はまだ仮定しない。

## 3. 隣接交換方向の微分

2 または 3 段を固定し、段数を $n$、元のハザード列を $b_j$、$u_j=b_j/q$ を $X,Y$ または $X,Y,Z$ とする。この段落の $b_j$ は局所添字である。$\Pi=\prod_{j=1}^n(1-b_j)$、$z=q+\sum b_j$ とし、ブロックの右端に来る測度 (2) を $\mu=\delta_1+\mu^n$ と書く。ここで上付き $n$ は非根部分を表す。$h$ は全列の $h_0$ である。
$$
 D_l=\partial_X-\partial_Y,\qquad D_r=\partial_Y-\partial_Z,\quad
 p_l=(1-q\epsilon)(1+(L-q)\epsilon),\quad
 p_r=(1-q\epsilon)(1-(W+q)\epsilon).
$$
微分を取ってから $X,Y,Z$ に $\epsilon,L,W$ の式を入れる。どちらの方向でも $z$ と $\mu$ は一定である。$d$ を変える寄与は左で $qCh(x-a)/((1-x)(1-a))$、右も同様。それ以外は $d$ を固定した局所作用だけを計算する。

入力 $U$ から $U'(0)(q+t)$ を引いても (2) の保存則から微分は不変。従って $R=R_{i-1}(0),\, P=-U''$ で
$$
 \widetilde U(t)=-R-\int_0^t(t-v)P(v)dv
$$
を使ってよい。(1) の第 2 枝を一度も使わない項の和は $s=1-t,\ y=1-s\Pi$ として
$$
 \widetilde U(y)+\kappa\left(\sum_j b_j-s(1-\Pi)\right)
$$
である。残りの和を $J(t)$ とする。$D_l\Pi=q(a-x)\Pi/((1-a)(1-x))$ より
$$
 \begin{aligned}
 \mathcal D &= Ch+\Pi\mu\left[s\left(\kappa+\int_0^y P(v)dv\right)\right],\\
 -p_l D_lT_\kappa/\epsilon^2&=q^2\mathcal D L+
                      \mu[p_l D_l J]/\epsilon^2,\\
 -p_r D_rT_\kappa/\epsilon^2&=q^2\mathcal D W+
                      \mu[p_r D_r J]/\epsilon^2 .
 \end{aligned}\tag{48}
$$
この共通の $\mathcal D$ を展開せずに残すのが重要である。

### 展開の作り方

$J$ を作る際の分岐を明記する。局所の高い添字から順に、現在の引数 $t$、これまでの重み $w$、$u=u_j,\ p=\sum_{\ell<j}u_\ell$ に対し

- 第 1 枝は引数 $t+qu(1-t)$ に移る。
- 第 2 枝は重みに $ut/(1+p+u(1-t))$ を掛け、引数 $qu(1-t)$ に移る。
- 既に第 2 枝を通った経路では、この分岐の前の項 $\kappa wqu t$ も $J$ に加える。終端でも同じ条件で $w\widetilde U(t)$ を加える。

第 2 枝の後は引数を $q l$ と書く。終端を $-R-q^2P(0)l^2/2$ に替えた式は、係数
$$
 f^{*}_0=R,\qquad f^{*}_1=q^2P(0)/2,\qquad f^{*}_2=q^2\kappa
$$
の線形結合である。shape/polynomials.py は各成分を $X,Y,Z$ の総次数 9 まで整数で展開し、方向微分する。$1/(1+p+u(1-t))$ は定数項 1 なので幾何級数でよい。次に $X=\epsilon/(1+\epsilon L), Z=\epsilon/(1-\epsilon W)$ を負の二項展開で代入し、$p_l,p_r$ を掛け、$\epsilon$ の 8 次まで残す。

$H=\mu^n1,\ M=\mu^n t,\ V=\mu^n t^2,\ m_j=\mu^n t^j,\ U_1=H-M,\ N=M-V,\ S_2=U_1-N$ とする。0,1 次は消え、2 次から (48) の右辺は
$$
 A+B L+\epsilon C_l,\qquad A+B W+\epsilon C_r,\qquad
 \begin{aligned}
 A&=(R+f^{*}_1)(M-2V-1)+qR S_2-f^{*}_2 N,\\
 B&=q^2\mathcal D+R(1-M+2V-qU_1).
 \end{aligned}\tag{49}
$$
$A,B$ はこの節の局所記号である。$C_l,C_r$ は展開の 3 次以上の項を $\epsilon^3$ で割ったものと、次節の誤差を合わせた厳密な値。2 段のときは第 1 式だけを用いる。shape/generate.py は係数 2 次と後述の 3 次差の恒等式を、根や非根をまとめる前の $t$ 多項式として検査する。

### 係数に必要な区間

[ LARGE の評価 ](LARGE.md) (39),(40) を使う。$h_\mu=\mu1$、$M=Q-zh_\mu$、$T=\min(Q-z,1-\exp(z-Q-X_{\rm tot}))$、$X_{\rm tot}$ は (11) の全列の対数補正の上限である。非根の引数は $[0,T]$ に入る。$V\le TM,\ V H\ge M^2$。$j\ge3$ では $m_j/m_{j-1}$ を Cauchy によるモーメントの対数凸性から $[V/M,T]$ で囲む。$M=0$ を含むなら $[0,T]$ を使える。$\Pi$ は $1-\sum b_j$ 以上かつ $\exp(-\sum b_j-[0,X_{\rm tot}])$ に含まれる。また
$$
 0\le \mu[s\int_0^yP]\le P_*[(1-\Pi)U_1+\Pi N].
$$
$A+lB$ には
$$
 (1-l)R(M-2V-1+qU_1)+f^{*}_1(M-2V-1)-(qR+f^{*}_2)N+lq^2\mathcal D
$$
と $M-2V-1+qU_1=Q-z-1-(z-q)H-qM-2V$ も使う。

## 4. 二種類の剰余

### 有理関数の級数

shape/majorants.py は第 2 枝を含む各成分の **微分** に対し、絶対係数を上から押さえる非負級数を作る。$q$ は $2/3$、開始 $t$ は 1、$X,Z$ は $\epsilon/(1-\epsilon)$、$Y$ は $\epsilon$ に上げる。減算は加算に、$(1+g)^{-1}$ は $(1-\bar g)^{-1}$ に置き換える。$\bar g$ は $g$ の非負上界級数である。各微分の始値には $D_l,D_r$ の係数の絶対値を使い、積の微分と逆数の微分の上界 $\bar g'/(1-\bar g)^2$ を適用する。最後に $(1+2\epsilon/3)(1+5\epsilon/3)$ を掛ける。

$\epsilon_0=1/32$ で各 $\bar g(\epsilon_0)<1$ を確認する。非負級数 $f$ について、8 次多項式 $f_{\le8}$ と有理数 $f(\epsilon_0)$ を同時に正確に計算すれば、$0\le\epsilon\le\epsilon_0$ で
$$
 0\le f(\epsilon)-f_{\le8}(\epsilon)\le
 \epsilon^9 \left\lceil\frac{f(\epsilon_0)-f_{\le8}(\epsilon_0)}{\epsilon_0^9}\right\rceil .
$$
よって $C_l,C_r$ には各成分のこの整数と $f^{*}_i$ の積の和を $\epsilon^6 h_\mu$ 倍した対称誤差を加える。

### 入力関数の二次近似

$c=1/(1-\epsilon), u=c\epsilon$ とする。各 $u_j\le u$。一度でも第 2 枝を通った終端では $0\le l\le nc\epsilon$。二つの $u_j$ にだけ係数 $\pm1$ の変化を加え、各枝の引数微分は絶対値で 1 以下なので、全経路で $|Dt|\le2q$、$|Dl|\le2$。第 2 枝の倍率は $u$ 以下、微分の絶対値は $1+2qu+u(2+2qu)$ 以下である。これは $|Dp|\le1$、分母 1 以上から従う。従って第 2 枝を含む終端の重みの和と、その微分の絶対値の和の上限はそれぞれ
$$
 \epsilon w_*,\quad w_*=nc(1+u)^{n-1},\qquad
 D_*=n(1+u)^{n-1}(1+2qu+u(2+2qu)).
$$
終端残差は $P_*' q^3 l^3/6$ 以下であり、$l$ に関する導関数の絶対値は $P_*' q^3 l^2/2$ 以下。$|p_l|,|p_r|\le1+\epsilon$ なので、$C_l,C_r$ はさらに
$$
 \pm(1+\epsilon)q^3P_*'
 \left(D_*(nc)^3/6+w_*(nc)^2\right)h_\mu
$$
で囲めばよい。小さい $\epsilon$ による除算は計算に残らない。

## 5. 1 回目の検査

shape/grid.cpp の pair は $n=2$ で、以下を (46) の全域の許容位置と段の大きさで調べる。$\ell_0$ は定数 .93 の binary64 値とする。
$$
 B>0,\qquad A+B\ell_0+\epsilon C_l(\ell_0)>0,\qquad
 A+B/8+\epsilon C_l([0,1])<0.
$$
ここでの $C_l(I)$ は $L\in I$ での全範囲を含む。最適点で $L\ge\ell_0$ と仮定する。$x+a$ を保ち $x$ を増やして $a$ を減らすと $L$ は連続に 0 まで減る。その途中で $L=\ell_0$ となる。順序は保たれ、$B_2$ も $a_m$ も増えない。従って (46) に留まり、(38) 上の強凸性と最適点での停留性から、ここで $D_l T_\kappa\ge0$ である。一方 (48),(49) が $D_l T_\kappa<0$ を与え矛盾する。これで $L<\ell_0$ を得た。次に停留条件と第 3 の不等式から $L>1/8$ である。

最初の対を含み得る $q$ では $A+Bq+\epsilon C_l([0,1])<0$、最後の対を含み得る $q$ では同じ式が正となることを調べる。最後の対は $q\ge Q-2a_m$ に入る。これより最初の対で $L>q$、最後の対で $L<q$。

さらに
$$
 \xi_{i+1}=\frac{\xi_i}{(1+\xi_i)(1-L\xi_i)}<\xi_i
$$
である。実際 $\ell_0(1+.029)<1$。(46) から $\xi_i\le a_1/r\le A/(500r)\le.0181$ に改善できる。$Q/r=\prod_i(1+\xi_i)$ なので
$$
 ma_1\ge r\log(Q/r)>.13,\qquad
 ma_m\le Q(1+\xi_m)\log(Q/r)<1.6 .
$$
ここでは $2.1<\log(Q/r)<2.35$ で十分である。3 項の $W$ は、2 番目の対で確認した逆数差に $q/(q+x)$ を掛けたものだから $0<W<1$ も従う。

## 6. 2 回目の検査

$\xi_i$ の改善を使って (40) の $P_*,P_*'$ だけ再計算する。$n=3,\ L,W\in[0,1]$ として (48) が 0 となる場所を調べる。$B>0$ を再確認し、$L=-(A+\epsilon C_l)/B$ および任意の中心 $l$ を使った $L=l-(A+lB+\epsilon C_l)/B$ による交差を取る。$W$ も同様である。さらに $\delta=W-L=\epsilon(C_l-C_r)/B$ で両区間を狭める。8 回で止め、その時点での外側の区間を用いる。反復による収束の仮定は不要である。

3 次係数の差は $(3-2L)A+D-\delta D'$ であり
$$
 \begin{aligned}
 D={}&-qR(N+q S_2)+q f^{*}_1[3S_2-N-2(1+V)]
        +f^{*}_2[1+M-q(2S_2-N)],\\
 D'={}&(R+f^{*}_1)(-3+5M-14V+6m_3)
   +R[q(2U_1-3(1+V))+3q^2 U_1]+f^{*}_2(1+V).
 \end{aligned}
$$
特に $-2q f^{*}_1(1+V)$ は根の寄与を含む。4〜8 次部分の差に $W=L+\delta$ を代入して $\delta$ の定数項 $F$ と $\delta$ をくくった部分 $\delta G$ に分ける。生成する表が diff0, diff1 である。既に $\epsilon^3$ で割ってあり、両部分に $\epsilon$ の 1 次以上の冪が残る。§4 の両誤差の和を $F$ の区間に加える。$J'=D'-G$ とおくと
$$
 (B+\epsilon J')d_*=(3-2L)A+D+F.
$$
$B+\epsilon J'>0$ を検査する。以下の等しい 2 式を区間で交差させる。
$$
 \begin{aligned}
 D_0&=(L-q)(2L-q),\\
 \mathcal W
 &=(3-2L)A+D+F+(B+\epsilon J')D_0/(1+2\epsilon(L-q))\\
 &=B[4L^2-3(1+q)L+q^2]+D+F\\
 &\quad+\epsilon\left[-(3-2L)C_l+(J'-2B(L-q))D_0/(1+2\epsilon(L-q))\right].
 \end{aligned}
$$
最後の行には $A=-BL-\epsilon C_l$ を使った。二次式は $L$ の中点での値に割線勾配と変位の積を足す。(47) の右辺は
$$
 -\mathcal W\,\frac{1+2\epsilon(L-q)}
 {(B+\epsilon J')q^2(1+\epsilon(L-q))(1-\epsilon W)}
$$
に等しい。これが $(.01,128)$ に入るかを検査する。これで (45) の証明が終わる。

## 7. 再現

主定理の再計算の後、このディレクトリで
~~~sh
./shape/replay.sh
~~~
とする。Python の最適化フラグを使わない。結果は results/shape-region.log、shape-grid.log、short-widths.log、shape-tests.log に書く。2 回の長列検査は (46) の $r,Q$ を $28\times64$ に分け、各々 565 区画で、連続した $q$ 区間と $0\le\epsilon\le\min(.00437/q,\xi(1+\xi))$ までを覆う。初期上限の $\xi$ は各端点区画での上界を使う。合格しない区画は $q$ または $\epsilon$ でさらに二分する。1 回目は 27154 葉、2 回目は 99461 葉となった。

補助テスト shape/test.py は有理数の入力に任意の線形項と三次項も付加し、(1) の全経路の微分を直接計算する。それを shape/terms.cpp が返す (49) と $C_l-C_r$ の区間と比較する。200 例、400 比較は実装の照合である。全称部分は上の式、係数の生成、領域の被覆による。
