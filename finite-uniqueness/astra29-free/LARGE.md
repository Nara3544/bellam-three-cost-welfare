# 一様範囲　m ≥ 200

この範囲では $m$ 個の未知の節点を列挙しない。最小点を含む凸集合を固定し、そこで二階変分を各段の 2 行 2 列の形式と、二つの端点に対する 2 行 2 列の形式に分ける。伝播してくる導関数は、その局所形式の双対ノルムで一括評価する。したがって 200 と有限の上限の間だけを調べる計算は含まない。

式番号は [MODEL](MODEL.md)、[ACTION](ACTION.md)、[ORDER](ORDER.md)、[VARIATION](VARIATION.md)、[FINITE](FINITE.md) に続く。後者は (28)〜(31) の恒等式と不等式だけを使い、有限範囲の被覆結果は使わない。

## 1. 共通の領域

[ORDER](ORDER.md) で $a_1<\cdots<a_m$ を得ている。$k_+$ を 200 段での shape_witness.hpp の試験点の上限とする。0 段の挿入により全ての $m\ge200$ で有効。prelude.cpp が (9) で $F_{k_+}\le0,d_c\le k_+ r$ を使い、$r\in[.0497,.0961],\ Q\in[.576,.7106]$ を得る。outer.cpp がこの条件と下記 §2,3 により、全最小点で次を確認する。
$$
 \begin{aligned}
 .0605&\le r\le .0777,& .6122&\le Q\le .6618,\\
 .06714&\le r-\tfrac14(Q-.64)\le .07252,&
 4.0378&\le \kappa\le4.05576,\\
 B_2&\le .00256,& a_m&\le .01124 .
 \end{aligned}\tag{38}
$$
$\kappa$ は真の最小値。以降、**この条件と $0<a_1\le\cdots\le a_m$ だけ**を仮定する二階微分の検査を行う。2 点の間で $T_\kappa=0$ や $d\le\kappa r$ は使わない。(38) は各 $m$ で凸である。

## 2. 段数を使わない大きさの評価

以下は bound.hpp の Env である。$B$ は $B_2$ の上界、$b$ は $a_m$ の上界とする。$b\le\sqrt B$ としてよい。各段 $q,a,z$ に対し
$$
 X\le B\left(\frac12+\frac b{3(1-b)}\right),\qquad
 a\le \min\{Q-q,b,B/(Q-q)\},\qquad a/q\le\xi .
$$
最後のため $\xi=b/r$ とできる。$Q-B/b>0$ のときは $\max\{B/(rA),b/(Q-B/b)\}$ でもよい。実際 $[r,Q-B/b]$ では $q(Q-q)$ が凹、以後 $b/q$ は減少する。$B$ を区間とする実装では切替点の式には固定した $b$ の上端を使う。

### 質量と二次モーメント

$M_*=Q-rH(r)$、$V_*=A M_*$ として、(28) の右辺の上限に
$$
 e_*=\min\left\{1+V_*,1-\frac{S}{2(1+\xi)}+\frac{Q(1+M_*)}{2}+V_*\right\}
$$
を使える。第 1 の上限は $H''\ge0$、第 2 は $\phi(w)\ge1/(2(1+w))$、両者に $\beta/\Omega\le1$ と $M_i\le M_*$ を使う。(29),(30) から
$$
 \begin{aligned}
 0&\le h_j-H(x)\le e_* B/(xQ),\quad x=q_j,\\
 -B\left[\frac{2A e_*}Q+\frac{4b M_*}3+\frac{S\xi}3\right]
 &\le V_j-V_c(x)\le B\left[(1+\xi)M_*+\frac{2b(H(r)-1)}3\right].
 \end{aligned}\tag{39}
$$
実際 $b<1/2$ で (30) の $e_i$ の係数は $[-2az,0]$ に入る。$V_c'''\ge-8M_*-2S/q$ を使い、上からは $a^3\mu_i^n(ts^2/u)\le a^2\xi M_*$ を使う。生存係数は 1 以下である。計算は collective.hpp の boundU。さらに $M_i=Q-z h_i$、$M_i^2/(h_i-1)\le V_i\le (Q-z)M_i$ と交差を取る。

### $R,P,P'$ と端点重み

$\mathcal B(x)=\kappa(x-1)+(d+\kappa(1-r))e^{r-x}$ とする。$d\le\kappa(1+r)$、$b<1/2$ と、以下の分母の正を検査する。
$$
 \begin{aligned}
 L&=2(1+\xi)^2\left[(d+\tfrac{\kappa}2(B-r^2)_+)\frac{B}{rQ}
                 +\tfrac{\kappa}2 B\right],
 &P_*&=\frac{L}{1-\xi B},\\
 P_*'&=\frac{3\xi L+3\xi(1+\xi)B P_*}{1-b\xi B},&
 d e^{-A}&>P_*(Q^2-r^2)/2 .
 \end{aligned}
$$
すると全ての $j$ と $0\le t\le1$ について $0\le P_j(t)\le P_*,\ |P_j'(t)|\le P_*'$、また
$$
 \begin{aligned}
 R_j(0)&\le d+\tfrac{\kappa}2(q_j^2+B-r^2),\\
 -P_*(q_j^2-r^2)/2
   &\le R_j(0)-\mathcal B(q_j)
     \le \kappa B(q_j-r)/A .
 \end{aligned}\tag{40}
$$
(17) による同時帰納で示す。$R(0)$ の第 1 の上限は各 $a z$ の和による。基準関数の誤差は (12) で $d_c$ を $d$ に替え、$0\le\psi\le1/2$ と上記の仮定を使うと $[0,\kappa a^2]$、さらに $-(1-a)\int_0^a(q+l)P(l)dl$ が加わる。先頭 $j$ 段の二乗和は順序から $B(q_j-r)/A$ 以下である。$\mathcal B(q)\ge d e^{r-q}$ なので、$R(v)$ に必要な $0\le v\le a$ では下限と $d e^{-A}>P_*(Q^2-r^2)/2$ によって正が保証される。$\mathcal B$ を区間で計算する際は初期勾配が負でもよいように、$p=x-r$ の幅に $(d-\kappa r)_+$ を掛けて補正する。

次に (17) の曲率の非負が従う。その源の和は
$$
 \sum_i 2a^2zR(v)/u^3\le L
$$
である。実際 $z/u^3\le(1+\xi)^2/(qz)$ に (40) 第 1 式と (29) を使う。$a^3t/u\le a^2\xi$、$(1-a)^2\le1$ なので、最初の任意個の段で $P\le L+\xi B P_*=P_*$ が維持される。$P'$ の式にも同じ方法を使えば、右辺の非斉次項の和は $3\xi L+3\xi(1+\xi)B P_*$ 以下、末尾の項は絶対値の和で $b\xi B P_*'$ 以下である。

(26) の端点重みには
$$
 0\le Z_c(x)-Z_j^*\le(1+\xi)B/(2xQ),\qquad 1/Q\le Z_j^*\le1/x .
 \tag{41}
$$
実際 $Z_c'=Z_c-1/x$ と $0\le Z_c''\le 1/x^2$ より 1 段での誤差は $[0,a^2/(2q^2)]$。$x\le Q<1$ を使っている。(29) によって (41) となる。

## 3. (38) の確認で使う停留条件

prelude.cpp の後で $r,Q$ を二分し、outer.cpp が [ACTION](ACTION.md) 表の第 3 行の仮定と、既に (16) で得た $a_i\le.23<.36$ を満たす領域で
$$
 B_2\le -F_{k_+}/\lambda(Q),\qquad
 \lambda(Q)=(C_0H(r)+B(Q)/Q^2)/2
$$
を使う。右辺の $B(Q)$ は [ACTION](ACTION.md) の基準関数である。$a_1\le A/200,\ a_m\le\sqrt{B_2}$ を出発値とし、(7),(8)、$h\le H(r)-F_{k_+}/d$ および
$$
 J_m=\kappa-\Delta-(C-1)h
 =a_m\left[\frac{Ch}{1-a_m}+\frac{R_{m-1}(0)}{(Q-a_m)Q}
               -\frac{a_m}{2Q}\bar P\right],\quad
 \Delta\in R_m(0)/(QS)-[0,P_*]/(2S)
$$
を使う。$\bar P\in[0,P_*]$。順に (10) の非負の分解または $G\le U_c$、(22),(27),(31) による。$J_m>0$ は $K_m(1)=[N_{m-1}]_{0,a_m}>0$ からも分かる。

さらに $T_i\le1/2,\ \xi\le1/2$ の場合の (23) を使う。根以外で $K_R\le0,\ K_R+qL_R\le0$ は (33) 直前の表示による。よって $R_v$ の掛かる項は $K_i+(q-r)L_i$ の中で非正。曲率の正の項は $s t P_*+(v+t z/u)s^2 P_*/2\le P_*$ なので、全体は $\kappa+P_*$ 以下。根では (27) から $rR(0)/(q^2 z)$ 以下である。$h_i\le h$ だから
$$
 A J_m\le B_2\left\{\frac{Ch}{1-a_m}+(\kappa+P_*)(h-1)+
 \frac{r}{2A}\left[(1+\xi)(d+\tfrac12\kappa B_2)(r^{-2}-Q^{-2})+
     \kappa\log(Q/r)\right]\right\}.
$$
ここで (40) 第 1 式と (29) と同じ負の共分散の議論を $1/(q^2z),1/z$ に使った。$\sum a/(q^2z)\le (1+\xi)(r^{-2}-Q^{-2})/2,\ \sum a/z\le\log(Q/r)$。これで得た範囲の包絡が (38) 以内であることを外向き計算で判定する。

## 4. 局所二次形式に差分を加える

ここからは (38) 全体。二変数の区画 $r\in[r_l,r_h],Q\in[Q_l,Q_h]$ を一つ固定し、$r_*=r_l$ とする。$r_*$ は以後固定数。各区画で別の補助関数を使ってよい。
$$
 \theta(x)=-.4/x^2-4.15/x+6-26x^2+
     (.39/r_*^2+4.05/r_*-6)(r_*/x)^7 .
$$
この関数の係数は証明に有効な試行値である。$\theta\le0$ を区間で検査する。$\chi=2^{-8}=1/256$ を固定し、$T_\kappa''-\chi(\rho^2+Y^2+\sum_i w_i^2)$ を評価する。各段で (24) の局所形式 $x_i^T\mathcal M_i x_i-\chi w_i^2$ から
$$
 a_i\{\theta(z)\eta_i^2-\theta(q)\eta_{i-1}^2\}
$$
を引いた形を $x_i^T M_i^\theta x_i$ と呼ぶ。$x_i=(w_i,a_i\eta_{i-1}/q)^T$ なので
$$
 M_i^\theta=
 \begin{pmatrix}
 E_i^*-\chi-a\theta(z)&G_i^*-q\theta(z)\\
 G_i^*-q\theta(z)&H_i^*-q^2[\theta]_{q,z}
 \end{pmatrix}.
$$
$[\theta]_{q,z}$ は割線勾配であり、冪の差の因数分解で $a=0$ まで特異性なく計算する。引いた項の総和は
$$
 a_m\theta(Q)Y^2-a_1\theta(r)\rho^2+
 \sum_{i<m}(a_i-a_{i+1})\theta(q_i)\eta_i^2\ge a_m\theta(Q)Y^2 .
$$
$M_i^\theta$ の正定値性を全ての可能な $q,a$ で検査する。以下で
$$
 E^2=\sum_i x_i^T M_i^\theta x_i,\qquad
 \mathcal N(v)^2=\sum_i a_i^2 v_i^T (M_i^\theta)^{-1}v_i
$$
とおけば $\sum_i a_i|v_i^Tx_i|\le\mathcal N(v)E$ である。

### 各 $\mathcal N$ の上限の作り方

区間 $[q,z]$ に $v_i^T(M_i^\theta)^{-1}v_i$ という高さを置く。どの許容段列に対しても各位置 $x$ でこれを上から抑える階段関数 $H_v(x)$ を作れば
$$
 \mathcal N(v)^2\le B\sup_{r\le y<Q}
       \frac{\int_y^Q H_v(x)dx}{Q-y}.
 \tag{42}
$$
実際、$[q,z)$ に高さ $a_i$ を置いた非減少関数は、末尾区間の指示関数の非負線形結合であり、積分は $B_2\le B$ である。積の積分に適用すればよい。

collective.hpp の Checker は $[r_l,Q_h]$ の連続した小区間で段の始点 $q$ を覆う。各小区間に前節の上限から段の最遠到達点 reach を与え、許される段長全体を区間分割する。single が $M_i^\theta$ と下記の全てのノルムの被積分量を検査する。一つの小区間上の $H_v$ として、同区間以前に始まり、その左端へ reach が達し得る全小区間の上限の最大を使う。$Q$ が動くので $Q_l$ より右の点では最大値を使い、$[r_l,Q_l]$ では $Q_l$ で終わる末尾区間の平均の最大を求める。階段関数の各区間内で平均は単調か一定なので、左端が区切りにある場合の検査で足りる。$Q_l$ をまたぐ末尾平均も両側の平均の凸結合である。

## 5. 伝播項をまとめて評価する

(24)〜(27) の記号を使う。$P_i^*=-\widehat U_i''$ と (40) の $P_*$ は別の量である。局所ベクトルを次のように定める。
* $l_i$ は $\mu_i(K_i^0,qL_i^0)$ に (27) で $\delta=1,P^*=0$ を入れたもの。
* $b_i'$ は同じ式に $\delta=0,\ |P^*|\le1$ の任意の曲率関数を入れたもの。許容する全ての値で区間を取る。
* $z_i=(1/(1-a_i),0)^T$、$g_i=d_i+Z_i^*r_i$。従って $Z=\sum a_i z_i^Tx_i$。
* $r_i,d_i,p_i(t)$ は (25) の直前の定義である。積分評価も含め、必要な $t$ は $[0,Q-q_i]$ に入る。この範囲は (25) の $y,v$ を介して前段の範囲に入るので閉じている。

各項の (42) による上界を、実装と対応させて
$$
 {\tt CR}\ge\mathcal N(r),\quad{\tt CP}\ge\mathcal N(p),\quad
 {\tt BR}\ge\mathcal N(l),\quad{\tt BP}\ge\mathcal N(b'),\quad
 {\tt ZZ}\ge\mathcal N(z)
$$
とする。$p_i(t)$ は各段で任意の $t$ を選んでよい。変分の端点の項を
$$
 v=-r/(1+r),\qquad d_0=Cv-r\sigma,\qquad d_1=C-1,\quad
 D_0=d_0\rho+d_1Y,\qquad \delta_0=D_0+C Z
$$
と書く。$\pi_i=\prod_{j\le i}(1-a_j)$、
$X_*=\max_i|\delta_i-\pi_i D_0|,\ L_*=\max_i\sup_{0\le t\le Q-q_i}|P_i^*(t)|$ とすれば (25) から
$$
 X_*\le({\tt CR}+C{\tt ZZ})E+J L_*,\qquad
 L_*\le{\tt CP}\,E+D_*(|D_0|+X_*),\qquad
 J=(Q^2-r^2)/2,\quad D_*=2(1+\xi)^2B/(rQ).
 \tag{43}
$$
第 1 式で $\sum a(q+a/2)=J$。第 2 式では $\sum 2a^2 z/u^3\le D_*$ を (29) から使った。前段曲率の上限に掛かる係数は
$$
 (1-a)^2+a^3t/u+\frac{2a^2 z}{u^3}(qv_i'+(v_i')^2/2)
 \le1+a[-(2-b)+b\xi+2\xi^2(1+\xi)(Q+b/2)]
$$
である。ここで $v_i'=a(1-t)$。角括弧が負であることを checkcorr が検査する。従って前段までの最大値から増え得る分は源だけで、(43) を得る。

$JD_*<1$ も確認し、
$$
 \begin{aligned}
 L_*&\le p_s E+p_d |D_0|,&
 p_s&=({\tt CP}+D_*({\tt CR}+C{\tt ZZ}))/(1-JD_*),&
 p_d&=D_* /(1-JD_*),\\
 X_*&\le x_s E+x_d |D_0|,&
 x_s&=Jp_s+{\tt CR}+C{\tt ZZ},&
 x_d&=Jp_d
 \end{aligned}
$$
とする。(24) 最後の双線形項で $\delta_{i-1}$ のうち $\pi_{i-1}D_0$ だけを残すと、残りの絶対値は
$2E({\tt BR}\,X_*+{\tt BP}\,L_*)$ 以下。(26) の積分和の絶対値は $(A-J/Q)L_*$ 以下である。これは $Z_{i-1}^*\ge1/Q$ と非負重みによる。

## 6. 残る端点二変数

$M=S-rh,\ h=h_0$ とし
$$
 y_r=Chv-MC/r,\quad y_Y=Ch+C Z_0^*,\quad
 \begin{aligned}
 {\tt ER}&\ge\mathcal N(y_r z_i+\pi_{i-1}d_0 l_i),\\
 {\tt EY}&\ge\mathcal N(y_Y z_i+\pi_{i-1}d_1 l_i+g_i).
 \end{aligned}
$$
これらも (42) で同時に検査する。$\pi_{i-1}\in \exp(r-q-[0,X])$ である。$Z$ と $\pi_{i-1}D_0$ の係数を加算してからノルムを取る点が重要である。$ChZ^2\ge0$ を捨て、(24) を整理すると
$$
 \begin{aligned}
 T_\kappa''-\chi(\rho^2+Y^2+\sum_i w_i^2)\ \ge{}&Q_0(\rho,Y)+U E^2-2E(c_r|\rho|+c_Y|Y|)
                  -2|Y|(A-J/Q)p_d |D_0|,\\
 U={}&1-2({\tt BR}\,x_s+{\tt BP}\,p_s),\qquad
 t_d={\tt BR}\,x_d+{\tt BP}\,p_d,\\
 c_r={}&{\tt ER}+t_d|d_0|,\qquad
 c_Y={\tt EY}+t_d|d_1|+(A-J/Q)p_s,\\
 Q_0={}&-\chi(\rho^2+Y^2)+Ch(v\rho+Y)^2+
 \left(-\frac{Ch}{(1+r)^2}+\frac{Md}{r^2}-[(1+r)h-S]\sigma\right)\rho^2\\
 &-\frac{2M}r\rho(Cv\rho+d_1Y)
 +\left(a_m\theta(Q)-\frac{R_m(0)}{Q^2}\right)Y^2
 +2Y(\sigma\rho+Z_0^* D_0).
 \end{aligned}\tag{44}
$$
checkcorr は $U>0$ を確認する。$E$ の平方を完成して $Q_0$ から
$$
 \frac{(c_r|\rho|+c_Y|Y|)^2}U
   +2(A-J/Q)p_d |Y|(|d_0|\,|\rho|+|d_1|\,|Y|)
$$
を引く。対角は対応する量を引き、非対角は両符号の区間を加える。最後の 2 行 2 列の成分を $a',b',c'$ として、対角の正、行列式の正、および余裕を確認するため $(b')^2/(a'c')<.96$ を検査する。$\rho=Y=0$ で方向が非零なら $E>0$ なので、(44) からやはり狭義に正である。

zone.cpp は (38) の端点を 3 分した後、上の検査が通るまで区間を二分する。斜め帯と交わらない区画を除き、どの未解決区画も成功として扱わない。これで (38) 上の $T_\kappa$ は正定値なヘッセ行列を持つ。全最小点が同じ凸集合に入るため [FINITE](FINITE.md) の最終段落と同様に一意性と最小点での非退化性が従う。
