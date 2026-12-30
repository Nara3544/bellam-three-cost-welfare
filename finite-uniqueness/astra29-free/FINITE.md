# 有限範囲の検証　7 ≤ m ≤ 199

ここでは [MODEL](MODEL.md)、[ACTION](ACTION.md)、[ORDER](ORDER.md)、[VARIATION](VARIATION.md) の記号と結果を用いる。$\kappa$ は以下では真の最小値、$k_+$ は試験点での上限。計算の始点は (9) の $r,Q$ の長方形である。輪郭を先に述べる。

* (14)〜(15) が全節点の位置の範囲を与える。順序から、各段の長さと他の段の長さが同時に制約される。
* (22) を端から端まで同時に使う。各段で右端の量を左端の量と比較する式を、段数にわたって積み上げても誤差が増えにくい形にする。さらに、未知の最小値を含む連立方程式を一次式と区間剰余で包み、一次結合して各変数を絞る。
* 端点長方形を二分し、最小点の存在を排除できたか、または全変数が指定の近傍に入った場合だけその枝を終了する。この操作では局所解の存在や局所解の個数を仮定しない。
* 各 $m$ の一つの凸近傍について、(24) の正定値性を別計算で示す。初期長方形の各枝で異なる近傍を許してはいない。

以下はソースコードとの対応を含む証明である。段は数式で $1\le i\le m$、配列 a の添字は $i-1$、節点の添字は $0,\ldots,m$ である。

## 1. 初期の範囲と順序

filter.hpp の ClockMetric は $[r,Q]$ を 64 等分し、(15) の $\int\sqrt\lambda$ と各区切りまでの積分を中点和と台形和で包む。$\int_r^{q_i}$ と $\int_{q_i}^Q$ の両方に (15) を使い、区切りとの比較から $q_i$ が入る区間を得る。さらに $q_i\le r+iA/m$。$B_2$ は (15) と、その後の $\tau$ を使う式で更新する。$\tau$ は $\lambda(Q)$ の正の下界のおよそ 8 割で、後者の式では $U$ を $-F_{k_+}/\omega$ に緩める。

$\bar a=A/m,\ \mathcal V=B_2-A^2/m$ とおく。順序と、先頭 $i$ 個または末尾 $m-i+1$ 個のブロックに対する (15) 同様の Cauchy の不等式から
$$
 -\sqrt{\mathcal V\,\frac{m-i}{mi}}
 \le a_i-\bar a\le
 \sqrt{\mathcal V\,\frac{i-1}{m(m-i+1)}} .
$$
contract.hpp の order は $a_i$ が先頭 $i$ 個の平均以上、末尾 $m-i+1$ 個の平均以下という条件と $q_i=q_{i-1}+a_i$ を反復する。また
$$
 B_2=A^2/m+\sum_i(a_i-\bar a)^2,\quad
 X=m X(\bar a)+\tfrac12\sum_i\frac{(a_i-\bar a)^2}{(1-\xi_i)^2}
$$
で $\xi_i$ は $\bar a$ と $a_i$ の間。$C,d,h,\kappa$ も、(3)、(9)〜(11)、(15) および $\kappa\ge4.0378$ で囲う。

## 2. 正測度のモーメントを連続式との差で伝播する

flow.hpp の mass は (4) の直接評価を次の評価と交差させる。$M_c(x)=g(x)-1$ はこの節での連続量で、[MODEL](MODEL.md) 冒頭の費用平均とは別である。
$$
 \begin{aligned}
 V_c(x)&=\int_x^Q 2e^{2(x-y)}M_c(y)\,dy\\
 &=e^{2(x-Q)}+1+2Q-2(1+x)H(x)+
       2S e^{2x}\int_x^Q e^{-2y}\frac{dy}{y}.
 \end{aligned}
$$
右辺は $V_c'=2(V_c-M_c),\ V_c(Q)=0$ を満たす。$0\le V_c\le M_c$ で、$V_c,M_c$ は $x$ に関して減少、$Q$ に関して増加。$E_i,Y_i$ は (10) の段残差、$e_i=h_i-H(q_i)$、$v_i=V_i-V_c(q_i)$ とする。

各段で $q=q_{i-1}, a=a_i,z=q_i,\xi=a/q,\alpha=a/z,\beta=q/z,s=1-t,\Omega=1-\alpha t,u=z\Omega$ とおく。$[0,1]$ 上で $l/(1+\xi l)$ に比例する重みによる $g(q+al)$ の平均を $\bar g$ とすると
$$
 \frac{qz}{a^2}(E_i+Y_i)=
 1-S\phi(\xi)+q(1-\phi(\xi))\bar g+
       \beta\,\mu_i^n(t^2/\Omega).
 \tag{28}
$$
(10) の積分表示から出る。$\bar g$ の項は $[qg(z)/2,z g(q)/2]$ に入る。右辺を末尾の段にわたって上下から囲み、生存係数の積が $[e^{x-Q-X},1]$ に入ること、および $x=q_j,\, j<m$ について
$$
 \frac{\log^2(Q/x)}{m-j}
 \le\sum_{i>j}\frac{a_i^2}{q_{i-1}q_i}\le
 \frac{\sum_{i>j} a_i^2}{xQ}
 \tag{29}
$$
を使い $e_j$ を絞る。下限は $a/\sqrt{qz}=2\sinh(\log(z/q)/2)\ge\log(z/q)$ から従う。上限は重み $a_i$ で増加列 $a_i$ と減少列 $1/(q_{i-1}q_i)$ の共分散が非正であることと $\sum a/(qz)=1/x-1/Q$ から従う。末尾の二乗和には先頭の二乗和の下限 $(x-r)^2/j$ も使う。$M_i=M_c(z)-ze_i$ である。

(4) と $V_c$ の 2 次の Taylor 展開から
$$
\begin{aligned}
 v_{i-1}={}&(1-a)^2 v_i+a^2(M_c(z)-V_c(z))
       + a^3\mu_i^n(t s^2/u)\\
 &+a(a-2(1-a)z)e_i+\tfrac12\int_0^a l^2 V_c'''(q+l)\,dl.
\end{aligned} \tag{30}
$$
$V_c'''=8(V_c-M_c)-4M_c'-2M_c''$、$-M_c'\le H(q)-1$、$0\le M_c''=g''\le S/q$ より、最後の導関数は $[-8g(q)-2S/q,4(H(q)-1)]$ に入る。$g''\le S/x$ は $xg''=S(1+x)-x(2+x)H$ と $S\le(2+x)H$ から従う。$M=M_i,V=V_i,H_n=h_i-1$ に対して
$$
 M^2/H_n\le V\le T_i M,\qquad V^2/M\le m_3:=\mu_i^n t^3\le T_i V,\qquad
 \mu_i^n t s^2=M-2V+m_3\ge(M-V)^2/M.
$$
分母の正が確認できる場合だけ割る。$T_i\le\min\{Q-z,1-e^{z-Q-X}\}$。最後に (10) と $g$ の凸性から
$$
 G\le U_c-\sum_i\left\{-a_i^2g'(q_i)/2+a_i q_i e_i\right\}.
$$
停留点の検査ではここで (3) と交差を取る。正定値性の計算では停留条件を一切使わない。

前向きに伝える $R_i(0),P_i,P_i'$ は (17) を使う。$P_i,P_i'$ の区間は $t\in[0,T_i]$ 全体に対するもので、前段の $[0,T_{i-1}]$ は $[0,a]$ も含む。$R_i(0)$ はさらに (12) の $d_c$ を $d$ に替えた関数との差を取る。(12) と同じ誤差に $-(1-a)\int_0^a(q+l)P_{i-1}(l)dl$ を加えればよい。基準関数は $p=x-r$ を使うと $d e^{-p}+\kappa[p+(1-r)(e^{-p}-1)]$ で、$d\le\kappa r$ の下で $p$ に関して増加し、固定した $p$ について $d,\kappa,r$ の各変数についても増加する。

## 3. 終端の差 $\Delta$ を二通りに囲う

まず $\mathcal I_i=\int_0^1(1-t)P_i(t)\,dt$ と書くと
$$
 \Delta=\frac{R_m(0)/Q-\mathcal I_m}{S},\quad
 \mathcal I_i=\mathcal I_{i-1}+\frac{a^2 R_{i-1}(0)}{qz}
    -\int_0^a [1+a^2/z-(1+a/z)l]P_{i-1}(l)\,dl .
 \tag{31}
$$
$\mathcal I_i=U_i(0)+U_i'(0)-U_i(1)$ を (1) に代入すればよい。角括弧は $[0,a]$ で非負で、積分すると $a(1-a/2+a^2/(2z))$。よって $P_i$ の $[0,T_i]$ 上の評価だけで足りる。

次に contrast.hpp では (2) の終端を $\delta_0$ に替えた測度を $\mu_i^o$ とし、全質量と 1, 2 次モーメントを $h_i^o,M_i^o,V_i^o$ とおく。$d_i^o=h_i^o-(Q/S)h_i$ とすると
$$
 \begin{aligned}
 M_i^o&=Q-q_i h_i^o= (Q/S)(1+M_i)-q_i d_i^o,\qquad d_m^o=1/S,\\
 d_{i-1}^o&=(1-a)d_i^o+\epsilon_i,\\
 \epsilon_i&=\alpha^2\left[\mu_i^o(t^2/\Omega)
                  -(Q/S)\mu_i^n(t^2/\Omega)\right]-(Q/S)a^2/(qz),\\
 Q\Delta &=d\,d_0^o+\kappa\sum_i a_iq_i d_i^o=W_m/S+\sum_i W_{i-1}\epsilon_i .
 \end{aligned}\tag{32}
$$
(1),(2) の二つの終端の差を取った恒等式で、$W$ は (10)。$\mu_i^o$ の支持は $[0,T_i]$ に含まれ、毎回第一枝を通る質量 1 が $T_i$ にある。従って $M_i^o\ge T_i$, $T_i^2\le V_i^o\le T_i^2+T_i(M_i^o-T_i)$。2 次モーメントの更新は (4) の $h_i-1,M_i,V_i,\mu_i^n$ を $h_i^o,M_i^o,V_i^o,\mu_i^o$ に替えればよい。

## 4. 内部節点の方程式

(22) の $B_i^R$ を用い、局所量
$$
 \mathcal Z=qz B_i^R,\qquad
 \mathcal W=qz (B_i^R+q\mu_i L_i)
$$
を導入する。$R=R_{i-1}(0),P=P_{i-1}$ とする。(27) の $R_v$ の係数を $K_R,L_R$ とすると
$$
 K_R=\frac{-z+(z-1)t+2t^2-\alpha t^3}{z^2\Omega^2},
 \qquad K_R+q L_R=-\frac{ts}{z\Omega^2}.
$$
$H_n,M,V,m_3$ は §2 と同じ。以下の $\int_n$ は $\mu_i^n$ での積分である。
$$
 \begin{aligned}
 c_0&=2+2\alpha(z-1)-3\alpha^2 z,\quad c_1=-\alpha-\alpha^2(z-1-2a),\\
 \gamma&=1+\beta\left[z-Q+(z-2a)M+\int_n t^2\frac{c_0+c_1t}{\Omega^2}\right],\\
 s_1&=\int_n ts/\Omega=M-V+\alpha\int_n t^2s/\Omega,\\
 s_2&=\int_n ts/\Omega^2=M-V+\alpha\int_n t^2s(2-\alpha t)/\Omega^2,\quad
 f=\frac{Ch}{1-a}+\kappa(H_n-M),\\
 \mathcal Z&=qz f+R\gamma+Z_P,\qquad
 \mathcal W=qz f-q(\kappa q s_1+R s_2)+W_P .
 \end{aligned} \tag{33}
$$
実際 $\gamma=qz\mu_i K_R$ で、根の寄与は 1。残りの分子を $\Omega^2$ で割る際に定数と一次項を取り出し、$zH_n=Q-z-M$ とすると上式を得る。

$\delta(t)=\int_0^{v}(q+l)P(l)\,dl$、$\bar P=I_*/t$, $P_-=2A_*/s^2$, $P_+=2B_*/t^2$ と定義する。分母 0 では連続延長を取る。(27) から
$$
 \begin{aligned}
 k_P&=\int_n\delta(t)\frac{z+(1-z)t-2t^2+\alpha t^3}{\Omega^2},\\
 Z_P&=\beta k_P+qz\int_n st\bar P-\tfrac12 aq\,\mu_i(t^3 P_+),\\
 W_P&=q\int_n\delta(t)st/\Omega^2+qz\left[\int_n st\bar P+
 \tfrac12\int_n s^2(as+t/\Omega)P_--\tfrac12\mu_i(t^3 P_+)\right].
 \end{aligned}
$$
$T_i\le1/2,P\ge0$ なら $k_P\ge0$。$\delta(t)$ の範囲には $a(q+a/2)$ と、0 および $P$ の区間の凸包の積を使う。$\int_n s^3=H_n-3M+3V-m_3$、$\int_n s^2t/\Omega=M-2V+m_3+\alpha\int_n t^2s^2/\Omega$ で、$\int_n t^2s=V-m_3$ を使って囲える。flow.hpp の zw は $\mathcal Z,\mathcal W,\mathcal Z-\mathcal W$ をこのように計算する。差では $\int_n st\bar P$ が消える。

### 端点間の結合

定数 $l=.31,\ b=2.48$ とし $\theta(x)=l+bx,\ \Phi(x)=l\log x+bx$。これは検算のために選んだ座標で、最適な選択を仮定しない。$\nu_i=\Phi(z)-\Phi(q),\ F_i=q_iJ_i/\theta(q_i)$ と置く。(22) の左右は
$$
 F_i=\frac{a\mathcal Z}{q\theta(z)},\qquad F_{i-1}=\frac{a(\mathcal Z-a\mathcal W/z)}{q\theta(q)} .
$$
従って
$$
 \begin{aligned}
 c_i^f=\frac{F_i}{\nu_i}
 &=\frac{\mathcal Z}{\theta(z)(bq+l\log(1+\xi)/\xi)},\\
 d_i^f=\frac{F_{i-1}}{F_i}
 &=1+a\frac{b(\mathcal Z-\mathcal W)-l\mathcal W/z}{\theta(q)\mathcal Z}.
 \end{aligned} \tag{34}
$$
プログラムは両者の正を確認してから使う。$L_j^f=\sum_{i\le j}\nu_i/F_j,\ R_j^f=\sum_{i>j}\nu_i/F_j,\ I^f=\Phi(Q)-\Phi(r)$ とすれば両端の空和を 0 とし
$$
 \begin{aligned}
 L_i^f&=L_{i-1}^f d_i^f+1/c_i^f,& R_{i-1}^f&=(R_i^f+1/c_i^f)/d_i^f,\\
 F_i&=I^f/(L_i^f+R_i^f),&
 \nu_i&=I^f/\{1+c_i^f(L_{i-1}^f d_i^f+R_i^f)\}.
 \end{aligned}
$$
この計算と $\sum_{j\le i}\nu_j=I^f L_i^f/(L_i^f+R_i^f)$ によって全節点を絞る。$\Phi$ の逆は節点区間の中心からの平均値の定理を使う。端では (7),(22),(31),(32) を使う。具体的に (7) の根以外の項は $dz M_1/(z-a[0,T_1])^2$ に入る。最終段で $B_m^R=Ch/(1-a)+R/(qQ)-aP_+(1)/(2Q)$。

細分した $(q,a)$ での (34) には直接評価に加え、fine による中心からの一次評価を交差させる。$z=q+a$ とし、$h_i=H(z)+e_i,M_i=M_c(z)-z e_i,V_i=V_c(z)+v_i$ と $R$ の基準関数を代入する。$e_i,v_i$、基準関数との差、$Z_P,Z_P-W_P$、$\gamma$ の積分の $V$ に掛かる平均係数、$s_j-(M-V)$ は全て区間内の固定パラメータとする。任意の候補点でこれらの値を固定してから、$q,a$ だけを中心へ動かすので、この 2 変数の偏微分の区間で残差を評価できる。中心と候補点を含む直方体で評価し、端の制約 $q\ge r,\ z\le Q$ を保つ中心が採れないときはこの絞り込みを省く。$\log(1+\xi)/\xi$ の微分は $-\phi(\xi)/(1+\xi)$。

## 5. 一次式と剰余を使う絞り込み

newton.hpp の TaylorFlux は、中心からの変位を $x_j$ とする $m+4$ 変数 $(r,Q,\kappa,F_0,a_1,\ldots,a_m)$ に対して
$$
 \sum a_i=A,\quad T_\kappa=0,\quad F_0=rJ_0/\theta(r),\qquad
 \frac{a_i\mathcal Z_i}{q_{i-1}\theta(q_i)}
   =F_0+\sum_{j\le i} d_j^*,\quad
 F_0+\sum_{j\le m}d_j^*=QJ_m/\theta(Q)
 \tag{35}
$$
を使う。ここで $J_0,J_m$ は (22) の端点式で
$$
 d_i^*=F_i-F_{i-1}=\frac{a^2}{\theta(q)\theta(z)}
 \left[\frac{l\mathcal W}{qz}-\frac{b(\mathcal Z-\mathcal W)}q\right].
$$
内部の $q_i$ は $r+\sum_{j\le i}a_j+\omega_i(A-\sum a_j)$ としてよい。$\omega_i$ は中心の長さから選んだ任意の固定数。中心自体は (35) を満たす必要がない。

### 一次式の作り方

affine.hpp の AF は量 $y$ に対し、$y=c_y+B_y x+e_y$ と $t_y\ni y-c_y$ を同時に保持する。$c_y$ は中心値または任意の基準値、$B_y$ は行ベクトル、$e_y$ は区間剰余。各演算に現れる実数は外向きに囲う。変数の初期剰余は 0、未知の区間だけを持つ量は中心からのずれをそのまま剰余とする。積と商では通常の一次の積・商の規則に加え
$$
 e_{uv}=c_u e_v+c_v e_u+t_u t_v,\qquad
 e_{u/v}=(e_u-c_{u/v}e_v-t_{u/v}t_v)/c_v,\qquad
 t_{u/v}=(t_u-c_{u/v}t_v)/v .
$$
関数は中心での接線と二次の Taylor 剰余。$H$ の偏微分は [ACTION](ACTION.md) §1 による。clip は別経路の範囲で $t$ を狭めるだけである。$t$ の上界に、候補点でのみ成り立つ条件を使ってもよい。$c$ と実際の点の間で微分評価をするときは、両者を含む区間を使う。

calcterm.hpp の $\phi$ は $\phi'=(\log(1+\xi)-2\xi\phi)/\xi^2$、積分表示から $0\le\phi''\le1/6$。$\psi$ は $\psi(a)=\int_0^1(1-t)e^{-at}\,dt$ を使い、$0\le\psi''\le1/12$。$\psi,\psi'$ の評価は交代級数をそれぞれ $a^7,a^4$ で止め、次の正項まで含める。(28) の平均の重心
$$
 \bar l=\frac{(1+\xi)/2-1+\phi(\xi)}{\xi(1-\phi(\xi))}
$$
は $\xi$ について減少する。実際、微分は $l$ と $-l/(1+\xi l)$ の重み付き共分散である。$0\le \xi\le.001$ では $2/(3(1+\xi))\le\bar l\le2/3$ を使える。$g''$ の全段内の範囲を $D_2$ とすれば、弦と関数の間隔および Taylor 展開から
$$
 \bar g\in g(q)+\bar l(g(z)-g(q))-\frac{a^2}8[0,\sup D_2],\qquad
 D_i\in a^2\left(-g'(z)/2+aD_2/6\right).
$$
この形で (10),(28),(32),(33) を評価する。(33) の $\gamma$ の積分は $c_0 V$ と、$t^3(2\alpha c_0+c_1-\alpha^2 c_0 t)/\Omega^2$ の積分の和に分ける。

### 区間剰余を持つ方程式の使用法

(35) の残差の包囲を $0=c+Bx+e$ と書く。任意の実数行 $w$ について
$$
 x_j\in -w(c+e)+(\mathbf e_j^T-wB)x .
 \tag{36}
$$
Inverter は $B$ の中心の近似逆行列を通常の浮動小数点演算で求めてその行を $w$ とし、(36) は全て区間演算で行う。従って逆行列の精度の仮定はなく、逆行列が計算できない場合は絞り込みを省略する。各 $d_i^*$ の剰余は後の式に共通に入るので、終端の重みから $j\ge i$ の内部行の重みを引いた係数に対して一度だけ加える。別の一次結合として、$T_\kappa,F_0$ の境界式と最終式をそれぞれ $r,Q,\kappa$ の変位が現在の区間にあるという自明な式に替える。ここでは終端行に $d_i^*$ の剰余を加えない。

## 6. 外側の被覆と内側の正定値性

cover.hpp の Count は (9) から各端点区画にこの節までの必要条件を適用する。区間の共通部分が空なら除外できる。$r,Q$ の各区間を狭めた場合は、その残りの長方形だけを分ければ十分である。幅が広くて割れないなどの理由で計算が中断した区画も細分する。オーバーフローや最終的に未解決の枝は合格扱いにしない。

各 $m$ の試験点は tune.hpp の Fit で得た正の段の列と半径で、オッズは precise.hpp で別に囲い $[k_-,k_+]$ とする。local.hpp の Target の近傍は次の範囲と非減少条件、$Q=r+\sum a_i$ の共通部分である。表の半径は中心からの片側幅である。

| $m$ | $r$ | $Q$ | 各 $a_i$ の相対幅 | $\kappa$ の範囲 | 局所検査の分割 |
|---|---:|---:|---:|---:|---:|
| 7〜11 | .001 | .0035 | .023 | $[k_--.006,k_+]$ | $3\times3$ |
| 12〜199 | .0005 | .002 | .030 | $[k_--.010,k_+]$ | $1\times1$ |

r,Q の二方向の分割は端点の表示区間全体を閉区間で覆う。内側の検査では $X$ を各 $a_i$ の中点 $\bar a_i$ から Taylor 展開し、一次項を任意の固定数 $b_0$ で
$$
 b_0(A-\sum\bar a_i)+\sum_i(X'(\bar a_i)-b_0)(a_i-\bar a_i)
$$
と書き換える。全域で $d<\kappa r$ も検査する。上記 §2 の質量・曲率だけを使い、(24)〜(27) を各基底ベクトルで評価する。$h\le S/r<100,\ V_i,M_i\in[0,1], |v_i|\le1$ は (2) と $Q<1$ からも従う。finite.hpp の Dense は $x=(\rho,Y,w_1,\ldots,w_m)$ として $\eta_{i-1}=\rho+\sum_{j<i}w_j$ を使う。$\rho-Y+\sum w_i=0$ の超平面に制限したとき (24) に一致する対称行列 $A$ の区間を作る。例えば (25) の $P^*$ および $\delta$ は基底ごとに区間を持ち、(26) の積分は非負重みの積分 $a[1-Z_{i-1}^*(q+a/2)]$ と $P^*$ の区間との積で囲う。

さらに $\chi=2^{-8}=1/256$ として $A-\chi\,\mathrm{Id}$ の正定値性を検査する。以下この差を再び $A$ と書く。成分の近似中心 $A_0$ を取り、$\mathcal R_{ij}\ge |A_{ij}-(A_0)_{ij}|$ とする。$y$ を正のベクトル、$n=(1,-1,1,\ldots,1)^T$ とし、
$$
 B=A_0+\lambda nn^T-\operatorname{diag}\left((\mathcal R y)_i/y_i\right).
$$
$2|x_ix_j|\le x_i^2 y_j/y_i+x_j^2y_i/y_j$ から、超平面上で $x^TAx\ge x^TBx$。Verify は $B-.001\,\mathrm{Id}$ の近似 Cholesky 因子 $L$ を作り、$B-LL^T$ を外向きに再計算する。全行で対角成分が非対角成分の絶対値和より大きいときのみ合格する。これで $B$ は正定値。従ってこの近傍で
$$
 T_\kappa''\ge\chi\left(\rho^2+Y^2+\sum_i w_i^2\right)
$$
である。$y,\lambda,L$ の選択には数値精度の仮定がない。

任意の二つの最小点は同じ $\kappa$ に対して同じ凸近傍に入る。異なるなら線分の内部で $T_\kappa<0$ となり (3) に矛盾する。さらに最小点で $\nabla^2 K=\nabla^2 T_\kappa/G$ は正定値である。
