# 費用と価値の点数が比例する場合の先頭係数

## 1. 結論

[JOINT](JOINT.md) と同じ $\Gamma_{k,N}$ を使う。$k$ は 0 を含めた売り手の費用の点数の上限、$N$ は買い手の価値の点数の上限、$g$ は [CONTINUUM](CONTINUUM.md) の無制限値である。**両方を自由に選んだ場合** の次の極限がある。

$$
 \boxed{\quad
 k,N\to\infty,\quad k/N\to\rho\in(0,\infty)
 \quad\Longrightarrow\quad
 N(\Gamma_{k,N}-g)\longrightarrow
 C(\rho)=\max_{t>0}\frac{Z(t)^2}{D_*(1+\rho t)} .
 \quad}\tag{W1}
$$

$t$ は買い手 1 点の価格を 1 としたときの売り手 1 点の価格にあたる補助変数である。固定した $t$ で必要なのは、**一つの買い手価値に対して費用を等間隔で何個置くか、一つの費用区間に対して買い手価値を何個どこに置くか** の二種類の有限の比較である。複数の費用と複数の価値が複雑に入り交じる形も下限に含める。[CELLS](CELLS.md) がそのための一次元の不等式である。

最大化する $t$ と、先頭係数に一致するために必要な両側の点の極限密度についても [PRICES](PRICES.md) で述べる。両側とも単一の分布を固定する必要がない。最適提示の同順位処理を替えても下限の式は同じである。

### 式の定義

最高価値 1 の連続極限の達成組 $(F_*,\nu_*)$、最善厚生の期待値 $D_*$、$a=a_*,T=T_*$、$f=F_*'$、$N_*$ を [BUYER-RATE](BUYER-RATE.md) の (B2) と同じものとする。$q_*$ は価値 1 の確率、$\nu_{*L}=\nu_*-q_*\delta_1$。$s\in[a,T]$ での関数の端点はこの区間からの連続延長で読む。$\lambda=1-g$ とし
$$
 \begin{aligned}
 w_*(s)&=\int (v-s)_+d\nu_*(v),\\
 \mathcal B(s)&=f(s)w_*(s)N_*'(s),\\
 D^+_*(s)&=\lambda\nu_{*L}([0,s])
        +\int_{(s,T]}(1-N_*(v))d\nu_{*L}(v)
        +N_*(s)\nu_*((s,1]),\\
 \mathcal D(s)&=f(s)D^+_*(s),\qquad d(s)=\mathcal D(s)/\mathcal B(s).
 \end{aligned}\tag{W2}
$$
$\mathcal B,\mathcal D$ は正の連続関数である。また
$$
 M_s=\frac{T-s}{1-s},\quad
 K_s(z)=\frac1{w_*(s)}
            \int_{(s,s+z(1-s)]}(v-s)\,d\nu_{*L}(v)
 \quad(0\le z\le1),\qquad L_s=K_s(1).
 \tag{W3}
$$
これは $(v-s)/(1-s)$ に $(v-s)_+$ の重みを付けた確率から、1 の原子を除いた累積分布である。

$d=d(s),K=K_s,M=M_s$ を [CELLS](CELLS.md) の (E1)–(E4) で使う。すなわち
$$
 \begin{aligned}
 V_n(s)&=\max_{0=y_0\le\cdots\le y_{n-1}\le1}
        \sum_{i=1}^{n-1}(y_i-y_{i-1})K_s(1-y_i),\\
 a_{j,1}(s)&=(1+d(s)/j)/2,\qquad
 a_{1,n}(s)=(1+d(s))/2-V_n(s),\\
 c_{j,n}(s)&=\mathcal B(s)a_{j,n}(s)\qquad(\min(j,n)=1),\\
 P_t(s)&=\min_{\min(j,n)=1}\sqrt{c_{j,n}(s)(tj+n)},\qquad
 Z(t)=\int_a^T P_t(s)\,ds .
 \end{aligned}\tag{W4}
$$
$j,n$ は正整数である。$V_1=0$。$Z$ はここだけの記号で [LIMIT](LIMIT.md) と区別する。$t>0$ なら比較する個数には $s$ に共通の上限がある。(E6) より $a_{j,n}>1/4$、さらに $a_{1,1}<9/4$ なので $tj+n\le9(t+1)$ だけで十分である。各量は $s$ で連続であり、$P_t$ は $t>0$ と $s$ について同時に連続である。

証明の依存関係は [CONTINUUM](CONTINUUM.md)、[JOINT §§3–7](JOINT.md)、[BARRIER §1](BARRIER.md)、[DOMINANCE](DOMINANCE.md)、[CELLS](CELLS.md)、[PRICES §§1–3](PRICES.md) である。後者の §§1–3 は (W2)–(W4) の関数だけについての計算で、(W1) を使わない。有限点数近傍の [MATCHING](MATCHING.md) や [FREE-SUPPORT](FREE-SUPPORT.md) は要らない。

## 2. 二つの損失を係数を落とさずに取り出す

下限には不利な処理を使う。$\gamma^-$ が下限から $o(1/N)$ 以内となる組を取り、$D=D_*$ にそろえる。(J1) または後の構成から $\epsilon=D_*(\gamma^--g)=O(1/N)$。両分布は [BARRIER](BARRIER.md) と [JOINT §3](JOINT.md) によって $W_1$ で達成組に収束する。

[DOMINANCE](DOMINANCE.md) の (P1)–(P7) の設定をそのまま使う。$B=.85,\ B_1=.95$、$\pi$ は売り手の費用が $B$ 以下の確率、$F$ はその条件付き累積分布である。買い手の低い部分は $\nu_L$、良い高値の部分は $\nu_H$、残りは $\nu_D$、$q=\nu_H([B_1,H])$。$x$ を $\nu_H/q$ で平均する操作を $\mathbb E_x$ と書く。$\omega_x=\nu_L+q\delta_x$、$w_x(s)=\int(v-s)_+d\omega_x(v)$。$G_x,h_x,G,h$ は (J4) の補間と差である。$G=G_H$ による (J5) の解は点数と区別して $N_G$ と書き、$\mathcal N=dN_G|_{[0,B]}+(1-N_G(B))\delta_B$ とする。

$l_0$ は全体での最小損失の下限。条件付けの外に対して全ての取引利得を失う場合を
$$
 \overline L(s)=L_{\rm tail}+\pi\int L_F(s,v)d\nu(v)
$$
と書くと、(P6) と同じ比較で $\overline L(s)\ge l_0$。次を定める。
$$
 \begin{aligned}
 D^+(u)&=\lambda\nu_L([0,u])+
    \int_{(u,B]}(1-N_G(v))\,d\nu_L(v)
       +N_G(u)\big(q+\nu_L((u,B])\big),\\
 J_x(s)&=\int_{v>s}\int_{(s,p_v(s)]}(v-c)dF(c)d\omega_x(v)
              -h_x(s)w_x(s).
 \end{aligned}
$$
$p_v(s)$ は $F$ への最小の最適提示である。すると
$$
 \begin{aligned}
 \epsilon\ \ge\ &
   \int(\overline L-l_0)d\mathcal N\\
   &+\pi\mathbb E_x
       \left[\int_0^B D^+(u)h_x(u)\,du
                      +\int J_x(s)d\mathcal N(s)\right],\\
 &\hspace{6mm} J_x(s)\ \ge\ c q(p_x(s)-s)
                 \qquad(\ell\le s\le B)
 \end{aligned}\tag{W5}
$$
となる。$c>0$ は一様に取れる。特に右辺の三つの積分は全て非負である。

実際、$P^\#-\overline L$ は (P5) の直前の $G-G_x$ の比較により $\pi\mathbb E_x\int(P_{G_x}-L_F)d\omega_x$ 以上である。$v\le s$ での差は $\int_0^v h_x$、$v>s$ での差は
$$
 \int_s^v h_x(t)dt-(v-s)h_x(s)
             +\int_{(s,p_v(s)]}(v-c)dF(c).
$$
最後の 2 項を合わせたものが平均して $J_x$。(P3) と [DOMINANCE §3](DOMINANCE.md) の最後の正の誤差の吸収を使うと、$\int_s^v h_x$ を落とさず $J_x$ の下限が成り立つ。$h_x=0$ は $B$ より上でも成立する。残りを $\mathcal N$ で積分すると $D^+$ の第 2、第 3 項になる。(P7) で保留できる (B6) の $\lambda\pi\int\nu_L([0,u]) h(u)du$ に $h\ge h_x$ を使い、第 1 項を得る。

### 買い手価値の直前までの距離

$Y=\{\ell,B\}\cup(\operatorname{supp}\nu_L\cap(\ell,B))$ とする。以後、添字 $Y$ の床関数はその左にある最大の点を与え、同じ値でもよい。費用 $c_i$ の条件付き確率を $f_i$ とする。$v>c_i$ について、[CANONICAL §2](general/CANONICAL.md) の閾値 $\theta_i(v)$ を条件付き売り手 $F$ で使う。$\ell\le s<v$ では $F(s)$ に正の下限があるので、最低費用を 0 としなくても同じ判定が使える。

$Y$ の隣接点を $l,r$ とすると、$(l,r)$ 内で $\overline L$ は非増加である。この間では買い手の退出がなく、参加していた買い手が取引する費用は増えるだけである。閾値が $\theta_i(v)\in(l,r)$ なら、この閾値を越えて減る額は条件付きで $f_i(v-c_i)$。従って $s\in(l,r)$ で $\overline L(s)-\overline L(r-)$ を積分し、$\overline L(r-)\ge l_0$ を使うと
$$
 \int(\overline L-l_0)d\mathcal N
 \ \ge\
 \pi\mathbb E_x\sum_i f_i
 \int_{v>c_i}(v-c_i)
   \{N_G(\theta_i(v))-N_G(\lfloor\theta_i(v)\rfloor_Y)\}
                 d\omega_x(v). \tag{W6}
$$
右辺は $\ell\le\theta_i(v)<B$ の項だけで、さらに $x,i,v$ ごとに必要な項だけ残してよい。$\mathbb E_x\omega_x=\nu_L+\nu_H$ により同じ低い価値を重複して数えない。閾値ちょうどに点があるとき右辺は 0 である。

## 3. 高い価値で補間される区間

以後、まず有限個の内部で交わらない正の長さの閉区間 $I\subset(a,T)$ を固定する。$x$ は、確率が 1 に近づく部分で一様に $x\to1$ かつ
$$
 \int_\ell^B(p_x(s)-s)ds\ \le\ N^{-1/2}
$$
としてよい。前者は $\nu_H/q\Rightarrow\delta_1$、後者は (W5) と $N_G'$ の正の下限による。以下この部分だけに (W5),(W6) を使う。

$G_x>F$ の各成分 $(b,e)$ で $[b,e]\subset I$ となるものをブロックとして取る。$u=e-b$、$\Delta F=F(e)-F(b)$ と置く。[JOINT §4](JOINT.md) によって、$G_x$ は両端で $F$ に一致し、内部では
$$
 G_x(s)=F(b)\frac{x-b}{x-s},\qquad p_x(s)=e .
$$
$F$ が有限階段なので右端 $e$ は費用の原子である。ブロックの個数 $j$ は $(b,e]$ に含まれる費用の個数とする。同じ費用を 2 回数えない。

最大長は $o(1)$ であり、$I$ との一部だけが重なる両端の成分を捨てても、その共通部分の長さは一様に $o(1)$ である。実際、共通部分の長さの二乗の半分が上の積分以下である。さらに
$$
 \sum_{[b,e]\subset I}u=|I|+o(1),\qquad
 \Delta F=(f(b)+o(1))u .\tag{W7}
$$
$F\le G_x\le G$、$G_x\to F_*$ は $I$ 上で一様、$G_x'$ は各成分内で $f(s)+o(1)$、残りの部分ではほとんど至る所 0 である。$G_x$ の $I$ 上の全増加量と $f$ の正の下限から (W7) となる。

$v>c_i$、$c_i\in(b,e]$、$v\le x$ とする。高値 $x$ で提示 $b$ が最適なので、$v$ でも $b$ で $c_i$ 以上の全提示に利潤で勝つか同点となる。$x$ では内部のどこでも必ず $e$ が選ばれる。従って
$$
 b\le\theta_i(v)<c_i,\qquad \theta_i(x)=b .
$$
$\delta=b-\lfloor b\rfloor_Y$ と置く。(W5) の $J_x$ の項と、(W6) の $x$ 自身の項からそれぞれ
$$
 \mathbb E_x\sum u^2=O(1/N),\qquad
 \mathbb E_x\sum \delta u=O(1/N) \tag{W8}
$$
を得る。以下の和は選んだ区間の完全なブロックに限り、期待値も選んだ高値の部分に限るが、全体の確率のままで計算する。$\delta$ も一様に $o(1)$ である。実際、$\nu_{*L}$ は各 $I$ の両端をまたぐ少し広い範囲でも、任意の開部分区間に正の質量を持つ。

### ブロックの厳密な寄与

$s\in(b,e)$、$v>s,\ v\le x$ のとき $p_v(s)\le p_x(s)=e$。$J_x(s)$ の取引増分は、各 $c_i\in(b,e]$ について $\theta_i(v)<s<c_i$ で生じる部分を積分すればよい。従って (W5) の後の二つの積分をこのブロックに限り、(W6) の対応する全項を加える。$\pi$ と $\mathbb E_x$ の内側で、合計は
$$
 \begin{aligned}
 C_{b,e}^{\,0}={}&
 \int_b^e h_x(s)(D^+(s)-w_x(s)N_G'(s))\,ds\\
 &+\sum_{c_i\in(b,e]} f_i\int_{v>c_i}(v-c_i)
        \big[N_G(c_i)-N_G(\lfloor\theta_i(v)\rfloor_Y)\big]\,d\omega_x(v).
 \end{aligned}\tag{W9}
$$
この形で $h_x$ を掛けた係数は負になることがある。先に各積分を切り分けた段階で非負性を使ったのはそのためである。

## 4. 各位置での受諾率を使って費用と価値を切り離す

ブロックの内部の点を $z_i=b+u y_i$、$i=1,\ldots,p$ とする。$z_0=\lfloor b\rfloor_Y$、$y_0=0$。次の二つを用いる。
$$
 \begin{aligned}
 \bar y&=\frac{1}{u\Delta F}\sum_{c_i\in(b,e]} f_i(c_i-b)
          \ \ge\ \frac12+\frac1{2j},\\
 \int_b^e h_x(s)ds&=u\Delta F(\bar y-1/2)+O(u^2\Delta F).
 \end{aligned}\tag{W10}
$$
実際、$G_x$ は端点の弦以下であり、$F(c_i)\le G_x(c_i)$。ブロック内の費用の確率を合計 1 にしたものを $p_i$、累積値を $P_i$ とすれば $(c_i-b)/u\ge P_i$。よって $\bar y\ge\sum p_iP_i=(1+\sum p_i^2)/2$。2 行目は弦と $G_x$ の差が $O(u^2)$ であることによる。

### 点ごとの値

内部の点 $z$ について、$v=z+\alpha(x-z)$、$0<\alpha\le1$ と置く。正規化した受諾率を
$$
 R(\alpha)=\frac{F(p_v(z))-F(b)}{\Delta F}
$$
とする。$0\le R\le1$、$R$ は非減少かつ左連続で $R(1)=1$。[DOMINANCE §2](DOMINANCE.md) の利潤の積分表示から
$$
 \int_0^1(1-R(\alpha))d\alpha
 =\frac{G_x(e)-G_x(z)}{\Delta F}
 =\frac{e-z}{u}\frac{x-b}{x-z}. \tag{W11}
$$
左辺は一様測度による積分である。一方、$(v-z)_+d\omega_x(v)/w_x(z)$ で $\alpha$ を測ると、1 の原子と低い部分がある。低い部分の累積分布は、点ごとに異なる $R$ に対しても使えるように、$K_b$ に一様誤差 $o(1)$ で近づく。これは $\nu_L$ が原子のない $\nu_{*L}$ に弱収束し、$x\to1$、$z-b=o(1)$、$w_x$ に正の下限があることによる。具体的には $s,z,\alpha$ を収束させる部分列ごとに、動く端点での積分の収束を使えばよい。1 の原子を含めずに比較する。

その重みでの $1-R$ の平均を $\kappa(z)$ とする。$1-R$ は全変動が 1 以下なので上の累積分布の誤差は積分にも $o(1)$ で効く。$K_b(\alpha)\le\min(L_b,h_b\alpha)$ を使い、$1-R$ を初期区間の指示関数の積分で表すと
$$
 0\le\kappa(z)
 \le\min\{L_b,h_b(1-y)\}+o(1),\qquad y=(z-b)/u.
$$
ここで $h_b=L_b/M_b$、分母 0 では 0 とし、(E1) は [PRICES §1](PRICES.md) による。(W11) の最後の係数が $1+O(u)$ であることも使った。特に $j=1$ なら $R$ は 0 と 1 のみで、(W11) の右辺がちょうど切替位置である。よって $\kappa(z)=K_b(1-y)+o(1)$。この場合も同点にどれだけ確率があるかを別途制限する必要はない。

### (E3) の出現

(W9) の床関数の項を $z_0$ から $z_1,\ldots,z_p$ で差分に展開する。内部の各 $z$ に対する差分 $N_G(z)-N_G(z_{\rm prev})$ を掛ける量は
$$
 \begin{aligned}
 &\sum_{c_i\in(b,e]} f_i\int_{v>c_i}
      (v-c_i)\mathbf1_{\{\theta_i(v)\ge z\}}\,d\omega_x(v)\\
 &\qquad = \Delta F\,w_x(z)\kappa(z)+O(u\Delta F).
 \end{aligned}\tag{W12}
$$
$v>z$ で $p_v(z)<c_i$ の順位が漏れる。$v\le c_i$ のものも含めて $(v-z)_+$ を掛けることによる差は順位当たり $u$ 以下。これで右辺を得る。従って閾値が点と一致しても差分がそのまま使える。

$N_G'$ は (J5) で $N_*'$ に、$w_x,D^+$ は $w_*,D^+_*$ にそれぞれ一様収束する。$N_G$ の各差分を長さと $N_*'(b)$ の積に替え、(W7),(W10),(W12) を使うと
$$
 \begin{aligned}
 C_{b,e}^{\,0}={}&
 \mathcal D(b)u^2(\bar y-1/2)\\
 &+\mathcal B(b)\left[
 u^2/2+\delta u
   - u\sum_{i=1}^p(z_i-z_{i-1})\kappa(z_i)\right]
   +o(1)(u^2+\delta u). \tag{W13}
 \end{aligned}
$$
実際、全てを $z_0$ に送る項の距離は $u\bar y+\delta$。$h_x$ を掛けた $-w_xN_G'$ の寄与と足せば $u/2+\delta$ になる。全ての差分で長さの和が $u+\delta$ 以下なので、$o(1)$ は費用と点の個数に依存しない。

(W10) を入れて $\kappa$ の誤差を除くと、(W13) は (E3) の $\mathcal B(b)C$ 以上になる。$j=1$ ではこの段階でも等号が保たれる。誤差の総和は (W8) により平均で $o(1/N)$。

## 5. 長い区間ごとの下限

$I$ ごとに $s_I\in I$ の係数に固定する。$j=1$ では全ての $K_b(z)$ を $K_{s_I}(z)$ に替える。$j\ge2$ では $\kappa$ を (E2) の上限以下に切ればよい。(W3) から $K_s(z)$ は $(s,z)$ で連続であり、$h_s\to0$ は $s\uparrow T$ で成立する。従って最大区間長 $\Delta$ に対し、これらの変更、$\mathcal B,d$ の固定の総誤差は (W8) によって $\omega(\Delta)/N$ 以下である。ここで $\omega$ は 0 に近づく関数。$\pi\to1$ による誤差も $o(1/N)$ である。

各 $I$ で、隙間を詰めてブロックを長さのまま連結する。隙間の中にあった点はその隙間を潰した位置に集める。左端には点を一つ加えてよい。右端に来た点はこの $I$ には不要である。ブロック内部の点やその順序は変わらず、$\delta$ は増えない。$\delta$ の項の係数は非負である。そこで $x,I$ ごとに (E5) を適用し、その後で Cauchy の不等式を使う。$s_I$ の係数での (E3) の合計に $\mathcal B(s_I)$ を掛けたものを $C_I^x$、詰めた長さを $S_I^x$、使用数を $k_I^x,n_I^x$ とすると
$$
 \begin{aligned}
 \sqrt{C_I^x(tk_I^x+n_I^x)}&\ \ge\ S_I^x P_t(s_I),\\
 \sum_I C_I^x&\ \ge\
 \frac{(\sum_I S_I^x P_t(s_I))^2}{tk+N+O(\#\{I\})}.
 \end{aligned}
$$
境界での点の処理を含めても費用を重複して使わず、買い手の個数の増加は各 $I$ で定数以下。全ての $x$ に **別々に** この個数の上限を使える。(W7) から $S_I^x\to |I|$。平均を取り、最初に $k,N\to\infty$、次に区間の分割を細かくし、最後に被覆を $[a,T]$ に広げると
$$
 \liminf N D_*(\gamma^--g)
       \ge \frac{Z(t)^2}{1+\rho t}\qquad(t>0). \tag{W14}
$$
最後の二つの極限は、固定した内部区間での誤差定数だけを使えばよい。

## 6. 逆向きに分布を作る

$[a,T]$ 全体を、最大長が $O(1/N)$ の小区間に分ける。区切りを $a=c_0'<c_1<\cdots<c_m=T$ と書く。ここで $c_0'=a$ は費用ではない。売り手は 0 に $F_*(0)$、各 $c_i$ に左の小区間までの $F_*$ の増分を置く。正費用の累積値は $F_*(c_i)$。価値 1 による補間 $G_1$ は厳密に $F_*$ で、各小区間が費用 1 個のブロックとなる。左端 $a$ から最初の費用までにも同じ式が成り立つ。

買い手の許す位置 $Y\subset[a,T)$ は $a$ を含み、$T$ までを含めた最大間隔を $O(1/N)$ とする。1 の重みを最初に 1 とし、高い方から順に次の操作を行う。処理中の価値を $v$、その重みを $p_v$ として、正費用 $c_i<v$ ごとに
$$
 y=\lfloor\theta_i(v)\rfloor_Y,\qquad
 p_y\ \text{に}\ p_v f_i(v-c_i)/E_F(y)\ \text{を加える}. \tag{W15}
$$
$y\ge a$、$y<c_i<v$ なので全て決まり、つねに非負である。最後に正規化し、重み 0 の点を除いたものを $\nu$ とする。床関数には元の $Y$ を使う。点数は $|Y|+1$ 以下である。

この組の不利な同順位処理での最小損失は $l_0=\sum_{y\in Y}p_y E_F(y)$ である。ここからは $p$ を確率単位とする。実際、留保価格 $R$ での損失から $l_0$ を引くと
$$
 \sum_v p_v\sum_{0<c_i<v} f_i(v-c_i)
     \mathbf1_{\{\lfloor\theta_i(v)\rfloor_Y\le R\le\theta_i(v)\}}
          + p_1 E_F(1)\mathbf1_{\{R\ge1\}}.
 \tag{W16}
$$
$R<v$ で閾値を越すまでの漏れの総量のうち、$R<y$ の部分は $l_0$ の該当項で相殺される。費用 0 の取引は正利潤なら漏れない。これで (W16) が出て、$R=T$ なら 0 となる。

$G_1=F_*$ の (C8) の留保価格分布を使う。この組自身の最善厚生の期待値を $D_N$ と書く。今回は (W5),(W6) の全てを等式で使える。実際、$x=1,\ \pi=1$、上の式から (W6) は等号、仮想損失と $\lambda W_{F_*}$ の平均は $[a,T]\cup\{1\}$ で (C8) により一致する。$W_F-W_{F_*}$ は低い価値に対する $\int_v^T h_1$、高い価値では 0。$T$ の留保価格の原子では $J_1(T)=h_1(T)=0$ であり、(W16) も 0 である。$s<a$ でも $h_1(s)=0$ で、$s<v\le1$ なら $p_v(s)=s$ である。従って
$$
 D_N(\gamma^--g)=\sum_{[b,e]} C_{b,e}^{\,0}, \tag{W17}
$$
ここで (W9) の $N_G$ は $N_*$ とする。

先に $w_x,D^+$ の有界性、$0\le h_1=O(u)$、$N_*'$ の有界性と $\theta_i(v)\ge b$ だけで (W17) が $O(1/N)$ となる。$D_N$ は 0 から離れる。費用が $F_*$ に収束し、価値はコンパクト区間にあるから、[JOINT §3](JOINT.md) または (C8) の後の一意性によって $\nu\Rightarrow\nu_*$、$D_N\to D_*$。よって (W13) の同じ導出が端点を含めて一様に使える。特にここでも (W12) は重み 0 の点を残した床関数で成り立つ。

## 7. 最適な個数配分を上限に移す

ここでは [PRICES §§1–3](PRICES.md) の関数についての結果を使う。(W1) の最大化変数 $t$ は正で有限である。ほとんど全ての $s$ で (W4) の最小化組 $j(s),n(s)$ は一つであり、$c(s)=c_{j(s),n(s)}(s)$ として
$$
 \begin{aligned}
 \xi(s)&=\frac{1+\rho t}{Z(t)}
                \sqrt{\frac{c(s)}{tj(s)+n(s)}},\\
 \int_a^T \xi j&=\rho,\qquad \int_a^T \xi n=1,\qquad
 \int_a^T\frac{c(s)}{\xi(s)}ds=\frac{Z(t)^2}{1+\rho t}.
 \end{aligned}\tag{W18}
$$
$\xi$ は 0 から離れ有界である。

各 $s$ の周囲で、長さ当たり約 $N\xi(s)$ 個の群を作る。一群の長さを $u$ とする。

- $(j,1)$ なら群を $j$ 等分し、各右端に費用を置く。買い手の点は群の左端だけである。各小区間に $j=1$ の (W13) を使うと、$\mathcal D$ を掛けた二乗項の和は $\mathcal D u^2/(2j)$ で、$\mathcal B$ を掛けた二乗項と $\delta$ の項の和は $\mathcal B u^2/2$ である。
- $(1,n)$ なら費用を右端に置き、群の左端と $V_n(s)$ の最大点 $y_1,\ldots,y_{n-1}$ を相対位置とする点を使う。群での $\delta$ は 0 で、(W13) より係数はちょうど $c_{1,n}(s)$ になる。

ここで係数は固定した $s$ のものであり、実際には連続性による誤差が加わる。どちらも合計の主項は $c_{j,n}(s)u^2$ である。

厳密には、有限分割の各区間 $I$ で $s_I\in I$ の値を使い、$\xi(s_I)$ を $(1-\eta)\xi(s_I)$ に減らしておく。$0<\eta<1$ とする。$j,n,\xi$ は有界で不連続点が零集合なので Riemann 積分可能。分割を十分細かくして固定し、各 $I$ を
$$
 m_I=\big\lfloor N(1-\eta)\xi(s_I)|I|\big\rfloor_{\mathbb Z}
$$
等分して各々を一群とする。大きな $N$ では、各群に置く費用と価値の個数に、費用 0 と最高価値 1 の各 1 点を加えても $k,N$ 以内である。$a$ を含み、両側の最大間隔は $O(1/N)$。群内の相対位置は $s_I$ のものを使う。$K_s(z)$ が同時に連続なので最適位置の連続性まで仮定する必要はない。

$N\to\infty$ の後に分割幅を 0 にすれば、(W17) の右辺を $N$ 倍した上限は
$$
 \frac1{1-\eta}\int_a^T\frac{c(s)}{\xi(s)}ds .
$$
$\eta\downarrow0$ として (W14) と一致する。(W1) が従う。不利な処理以外は [BUYER §5](BUYER.md) と同じく有限個の買い手の価値を十分小さく下げればよい。支持の上限を変えずに必要な上限へ任意に近づける。

**検算。** [cells.py](limit/cells.py) による係数の区間検査のほか、[blocks.py](stability/blocks.py) で留保価格の全変化点、不利な同点、(W15),(W16)、(W9) の後半の望遠和、(E5) の数値例を有理数で点検する。[ログ](results/blocks.log) に件数をまとめた。後者は証明の仮定ではない。
