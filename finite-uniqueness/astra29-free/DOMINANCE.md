# 価値を動かしたときの受諾率で、留保価格ごとに損失を比較する

[JOINT](JOINT.md) の記号を使う。ここでは平均する前の価格ごとの比較を証明する。[買い手の点数制限の先頭係数](BUYER-RATE.md) の下限に用いる。まず $(F_*,\nu_*)$ に近づく列という同じ局所仮定で議論する。全ての最悪値に近づく列に適用する際には [BARRIER](BARRIER.md) を使う。

## 1. 低い価値の一様なモーメント不等式

$H$、$F$、$G$、$\mathcal N$、$\nu_L,\nu_H,\nu_D$、$q$ は [JOINT §§3–7](JOINT.md) の通り、$D=D_*$ とする。$x\in[B_1,H]$、$\ell\le s\le B$ とする。列の十分先では
$$
 \int_{(s,y]} (v-s)\,d\nu_L(v) \le .98\, q(y-s)
 \qquad (s<y\le x). \tag{P1}
$$
高い価値の質量 $q$ を基準にこの定数を **1 より小さく** できることが重要である。低い価値の総量は $q$ より大きい。

[CONTINUUM](CONTINUUM.md) の低い測度 $\mathcal Q_*$ の単位、すなわち根の質量を 1 とした極限で
$$
 \frac{\int_{(c,y]}(v-c)d\mathcal Q_*(v)}{y-c}\le .97
 \qquad(c=.05,\ y>c)
 \tag{P2}
$$
を確認する。固定した $y$ で $(v-s)_+/(y-s)$ は $v\le y$ なら $s<y$ について非増加である。$\ell\to\ell_*>.05$ なので (P2) は極限で必要な全ての $s$ に使える。$q\to q_*>0$、$\nu_L/q$ は原子のない $\mathcal Q_*$ に弱収束する。従って $s,y$ に極限を持つ部分列を取れば、極限で $s<y$ なら積分が収束し、$s=y$ なら比はその縮小区間の質量以下で 0 へ行く。これで (P1) を得る。

### (P2) の検査

範囲 $a_*\le y\le T_*$ だけで足りる。$y<a_*$ では分子は 0、$y>T_*$ では分母だけが増える。(C4) の変数を $u$ とし
$$
 y(u)=1-\frac{e^{r_*-u}}{1+r_*},\qquad
 V(u)=(1-y(u))(G_0(u)-1)+(y(u)-c)(H(u)-1).
$$
この式での $H(u)$ は [ACTION](ACTION.md) の関数で、基準の高い価値とは異なる。$V(u)$ は $y(u)$ より上の $\int(v-c)d\mathcal Q_*$。$[r_*,Q_*]$ を 256 等分する。各 $[u_0,u_1]$ に対し $(V(r_*)-V(u_1))/(y(u_0)-c)$ は (P2) の左辺の上界となる。[buyer.py](limit/buyer.py) の整数区間計算で全上界の最大は $.95917$ 未満である。[計算結果](results/buyer-rate.log) に保存した。$q\to q_*$ には [JOINT §7](JOINT.md) の (J8) までの議論を使うだけであり、(J9) 以降は要らない。

## 2. 高い価値を一つにした比較

$s\in[\ell,B]$ を固定する。条件付き売り手 $F$ に対し $s<v\le x$ の最小の最適提示を $p_v=p_v(s)$、そこでの受諾率を $A(v)=F(p_v)$ とする。$F(s)$ は一様に正で、全て正の利潤が得られる。$p_v$ と $A(v)$ は非減少で左連続である。これは [JOINT §4](JOINT.md) の最適性による議論が $s<v$ 一般で成り立つこと、正利潤で部分列極限の受諾率も一致しなければならないことによる。$x$ に置いた質量 $q$ と低い部分を合わせて $\omega_x=\nu_L+q\delta_x$ とする。

最適利潤は価値についての凸関数で、左微分は $A(v)$ である。実際、$v$ での価格とその直前の最適価格による二つの直線で差商を挟める。$s$ での利潤は 0 だから
$$
 G_x(s)=\frac{(x-p_x)A(x)}{x-s}
       =\frac1{x-s}\int_s^x A(v)\,dv .
$$
$\sigma$ を左連続の受諾率の増加分を記録する正測度とし、$A(v)=A(s+)+\sigma((s,v))$ と書く。$w_x(s)=\int(v-s)_+d\omega_x(v)$ とすると
$$
 \begin{aligned}
 \int_{(s,x]}(v-s)(A(v)-G_x(s))d\omega_x(v)
  &=\int_{(s,x)}\left\{
   \frac{y-s}{x-s}w_x(s)-\int_{(s,y]}(v-s)d\nu_L(v)
  \right\}d\sigma(y)\\
  &\ge .02 q\int_{(s,x)}(y-s)d\sigma(y)\\
  &=.02 q(p_x-s)F(p_x).
 \end{aligned}\tag{P3}
$$
第 1 行は Fubini の定理による。$y$ ちょうどの買い手が増加前の価格を取るため内側は右端を含む。第 2 行では (P1) と $w_x(s)\ge q(x-s)$ を用いた。最後は $(x-s)(A(x)-G_x(s))=(p_x-s)A(x)$ による。

## 3. 利得の比較

$h_x=G_x-F$ とすると、$v>s$ に対して次は厳密な等式である。
$$
 L_F(s,v)-P_{G_x}(s,v)=
 -\int_s^v h_x(t)dt
 -(v-s)(A(v)-G_x(s))+\int_s^{p_v}(A(v)-F(t))dt .
$$
実際の損失を $\int_{p_v}^v(F(t)-A(v))dt$ と書けばよい。$v\le s$ の差は $-\int_0^v h_x$。最後の正の項は
$$
 (p_x-s)(F(p_x)-F(s))
$$
以下である。(J3) の $b(x)\le\eta$ から $p_x-s\le\sqrt{2\eta}$ が各 $s\ge\ell$ で成立する。$[s,p_x]$ で $p_x(t)\ge p_x(s)$ を積分すれば分かる。$F\to F_*$ がこの範囲で一様収束し、$F_*$ が Lipschitz なので、まず $\eta$ を小さく、次に列を十分先に取ると $F(p_x)-F(s)$ は任意に小さくできる。一方 $qF(p_x)$ には一様な正の下限がある。従って (P3) の改善の半分で最後の項を吸収できる。
$$
 \int L_F(s,v)d\omega_x(v)
 \le \int P_{G_x}(s,v)d\omega_x(v)-c_1q(p_x(s)-s).
 \tag{P4}
$$
$c_1$ は十分小さい $\eta$ に共通の正の定数にできる。

(J4) の第 1 行と $p_H(s)-s\le\sqrt{2\eta}$ により
$$
 0\le G(s)-G_x(s)\le C_1\sqrt{\eta}(H-x).
$$
$P_{G_x}-P_G$ は $v>s$ では $(v-s)(G(s)-G_x(s))$ 以下、$v\le s$ では非正である。(P4) を $\nu_H/q$ で平均する。$\omega=\nu_L+\nu_H,\ M_H=\int(H-v)d\nu_H(v)$ とすると
$$
 \boxed{\quad
 \int L_F(s,v)d\omega(v)
 \le \int P_G(s,v)d\omega(v)+C_2\sqrt{\eta}\,M_H
      -c_1\int(p_x(s)-s)d\nu_H(x).
 \quad} \tag{P5}
$$
$C_2$ は $\eta$ と独立に選べる。高い買い手を別々に処理してから共通の売り手の仮想損失に戻すため、買い手の点数制限を保てる。


## 4. 下限に使える単調な上界

元の売り手の $B$ より上の部分について、$D_{\rm tail}$ を最善厚生、$L_{\rm tail}$ を全ての取引利得の積分とする。両方とも元の売り手の確率のまま、買い手全体で積分する。次の関数を $[\ell,B]$ に定める。
$$
 \begin{aligned}
 P^\#(s)=L_{\rm tail}+\pi\left(
     \int P_G(s,v)d\omega(v)+\int L_F(s,v)d\nu_D(v)
     +C_2\sqrt{\eta}\,M_H\right).
 \end{aligned}
$$
元の条件付きの部分における実損失は、条件付き売り手だけへの実損失以下である。元の最適提示が $B$ を超えれば条件付きの全費用が取引され、そうでなければ条件付き売り手にも最適だからである。この事実と (P5) より
$$
 P^\#(s)\ge L^0(s)+\pi c_1\int(p_x(s)-s)d\nu_H(x)\ge l_0 .
 \tag{P6}
$$
$\nu_D$ の価値は全て $B$ より高い。従ってこの部分の損失は留保価格について非増加である。

$\epsilon=(\gamma^--g)D_*$ とすると次の **係数 1** の評価が成立する。
$$
 \begin{aligned}
 \epsilon\ \ge\ &
 \int (P^\#(s)-l_0)d\mathcal N(s)\\
 &+c_3\left[\int_{(B,\infty)}c\,dF^0(c)+\int v\,d\nu_D(v)
          +M_H+1-N(H)+\int(\ell-v)_+d\nu_L(v)\right].
 \end{aligned}\tag{P7}
$$
実際、左辺から第 1 行を引いた量は $\lambda D_*-\int P^\#\,d\mathcal N$。高い費用の $\lambda D_{\rm tail}-L_{\rm tail}$ は [COERCIVITY §2](COERCIVITY.md) の通りに評価し、負の部分を (J6) の半分で吸収する。条件付き売り手では $F\le G$ より $W_F(v)\ge W_G(v)$。$G$ の平均仮想損失と $\lambda W_G$ の差には、(J5) によって低い価値では $g(E_G(\ell)-E_G(v))_+$、高い価値では $(1-N(v))E_G(v)$ の余裕がある。従って $M_H$ の係数に一様な正の下限を取れる。最後に $C_2\sqrt\eta$ をこの下限の半分以下にしておけばよい。この選択は (J6) の $c_\eta$ に依存しない。

**売り手の補間誤差も保持できる。** $W_F-W_G=\int_v^B h(t)dt$ を $v\le B$ について残しておく。また (P6) は $s=B$ でさらに $\pi\int\int_0^v h(t)dt\,d\nu_L(v)$ の余裕を持つ。低い価値はどちらも不参加、高い価値は条件付きの全費用と取引するためである。$1-N(B)$ と低い価値の総量は一様に正。従ってこの原子での余裕を使えば $\int_0^B h=O(\epsilon)$ も出る。

## 5. 買い手のいない区間

$\ell\le l<r\le B$ で $(l,r)$ に買い手の価値がないとする。$l<s<t<r$ において
$$
 P^\#(s)-P^\#(t)\ge\pi\int_{(s,t]}w(c)dG(c),
 \qquad w(c)=\int(v-c)_+d\omega(v).
$$
$P_G$ は各価値での仮想損失であるからで、$\nu_D$ の実損失は非増加である。$P^\#(t)\ge l_0$ を使い、$t\uparrow r$、$s$ について積分して
$$
 \int_{(l,r)}(P^\#(s)-l_0)d\mathcal N(s)
 \ \ge\ \pi\int_l^r (N(c)-N(l))w(c)dG(c) .
 \tag{P8}
$$
右辺の $G$ に正の位置での原子はない。特に区間の終点で原子を持つ買い手にもそのまま適用できる。(P7),(P8) は (J13) のような距離の次数だけでなく、次の [先頭係数](BUYER-RATE.md) を与える。

