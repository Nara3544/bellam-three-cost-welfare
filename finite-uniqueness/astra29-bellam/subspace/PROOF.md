# 定理58　全段数に共通な主要部の曲率と、小さい固有値の個数

先行の [定理Cの条件 (a)](../../noon25-economics/PROOF.md) を、任意の段数に対し余次元高々3の部分空間で証明する。[一意性の一括証明](../single/PROOF.md) にはこの結果を使わない。

## 1　主張

記号と仮定は [定理56の (S0)](../chain/PROOF.md) にそろえる。すなわち
\[
\begin{gathered}
r=e^{\lambda_0}-1,\quad a_i=1-e^{-\ell_i},\quad A=\sum a_i,\quad L=\sum\ell_i,
\quad q_i=r+\sum_{j\le i}a_j,\quad Q=q_m,\quad P_i=\prod_{j\le i}(1-a_j),\\
C=(1+r)e^L,\quad d=C-1-Q,\qquad
 0\le a_1\le\cdots\le a_m\le .31,\quad .018\le r\le41/128,\\
 A\ge\max(.35,.315+.5r,.27+.73r),\quad L\le1.1,\quad L-A\le.074,\quad
 d\le4.36r,\qquad 4.03\le K\le 4.36.
\end{gathered}
\]
\(d\le Kr\) への強化は不要。対数座標 \((\lambda_0,\ell_1,\ldots,\ell_m)\) の直線上で、[木の第2世代までの和](../wide/FORMULAS.md) \(\widehat T=\widehat T_K\) の二階微分を取る。

**定理58。** 上の任意の点で
\[
 \dot r=\dot Q=\dot L=0                                                          \tag{F1}
\]
を満たす全ての非零方向で
\[
 \widehat T''>\frac1{16}\sum_i(x_i^2+y_i^2)
 \ \ge\ \frac1{32}\sum_i\dot a_i^2
 \ \ge\ \frac{4761}{320000}\sum_i\dot\ell_i^2 .                                    \tag{F2}
\]
ここで \(y_i=a_i\dot q_{i-1}/q_{i-1},\ x_i=\dot a_i-y_i\)。従って **ヘッセ行列の固有値のうち \(4761/320000\) 以下のものは重複度込みで高々3個**。全幅が等しければ高々2個。実際、その固有空間の直和と (F1) の共通部分は零であり、等幅なら (F1) の後二条件は同値である。

(F1) は評価点での一次条件である。曲がった水準集合の上で二階微分を取る主張ではない。例えば \(\dot Q=0\) でも \(\ddot Q\) は一般に0でなく、その項が重要になる。幅0を含む点でも全方向から (F1) を満たすものを取り、許容領域に向かう方向に限定しない。

さらに [長さ0の先頭連続区間](../wide/FORMULAS.md) の長さ \(X\) を直線上で動かす場合、\(Q,L\) にそれぞれ \(X\) を足し、\(\dot q_{i-1}\) にも \(\dot X\) を足して (F1),(F2) が成り立つ。この拡張で右端の和には \(\dot X^2\) を含めない。

## 2　相互作用を二つの望遠和で処理する

[二階微分の恒等式 (S7)](../chain/SPLIT.md) を使う。以下、1段に注目する際は
\[
 q=q_{i-1},\quad a=a_i,\quad b=1-a,\quad Z=q+a,\quad \delta=a/Z,
 \quad s=q-r,\quad l=Q-Z,\quad h_j=a_j/q_{j-1},\quad P=P_{i-1}.
\]
\(l\) は残りの物理幅、添字付きの \(l_i=\sum_{j\le i}a_j\dot\ell_j\) は累積変分。さらに
\[
 z_i=(x_i,y_i)^{\mathsf T},\quad {\bf1}=(1,1)^{\mathsf T},\quad
 \phi_i=\dot q_i/q_i,\quad
 y_i=a\phi_{i-1},\quad x_i=Z(\phi_i-\phi_{i-1}),\quad
 w_i=\dot a_i={\bf1}^{\mathsf T}z_i=b\dot\ell_i .
\]
(F1) は \(\rho=\epsilon=l_m=0\) に等しい。(S7) に [定理56 (S13)](../chain/PROOF.md) を適用すると
\[
 \widehat T''\ge
 \sum_i\left[z_i^{\mathsf T}(D_i-J_i^{\rm loss})z_i+
            2K a_i l_{i-1}N_i z_i\right].                                         \tag{F3}
\]
\(D_i\) は (S6)、\(N_i\) は (S3) の直後の行。残りの段を
\[
 u_j=P_{j-1}/P_i,\quad t_j=1-u_j,\quad
 H=\sum_{j>i}h_j,\qquad S=\sum_{j>i}h_j t_j,\qquad N=H-S
\]
で表すと \(N_i=P((1+q)/(qZ)-N,-N)\) である。

### 累積変分

\(c=4/5,\ V(q)=-cK/q^2\) とする。(F3) 右辺に
\[
 \sum_i \big[V(Z)l_i^2-V(q)l_{i-1}^2\big]=0
\]
を加える。\(l_i=l_{i-1}+aw_i/b\) であり、正の幅では \(l_{i-1}^2\) の係数が \(cK a(q+Z)/(qZ)^2>0\)。平方完成により各段から
\[
 K\left[\frac{c\delta^2}{b^2}{\bf1}{\bf1}^{\mathsf T}
    +\frac a{c(q+Z)} uu^{\mathsf T}\right],
 \qquad u=(Y+P(1+q),Y)^{\mathsf T},\quad Y=-PqZN-\frac{cq}{bZ}                         \tag{F4}
\]
を引けば下界になる。幅0では \(l_i=l_{i-1}\) で (F4) 自体が0になる。

### 節点の速度

\[
 \chi(v)=-\log(1-v)-v,\quad F(v)=\chi(v)/v,\quad F(0)=0,\qquad
 M=\min\left(.074,\,1.1-A,\,\log\frac{1+A+5.36r}{1+r}-A\right).
\]
幅の順序と \(F\) の単調性から
\[
 (Q-q)F(a)\le L-A\le M,\qquad B_{\rm free}=M-(Q-q)F(a)\ge0.
\]
ここで左辺に使ったのは \(i\) 以降の幅だけなので、先行する任意の幅 \(a_j\) には \(a_j^2/2\le\chi(a_j)\le B_{\rm free}\) が成り立つ。従って
\[
 t=s/A,\qquad \omega=a/A,\qquad
 \omega_-=\min(t,\omega,\sqrt{2B_{\rm free}}/A)
\]
とすれば、直前の相対幅は \(\omega_-\) 以下。

固定した \(r\) について [整数表](data.inc) から連続な区分双一次関数 \(U(t,\omega)\) を定める。表の選び方、補間、検査は [計算の証明](VERIFY.md) に記す。必要な性質は \(U(t,0)=0\) と第2引数について非減少であること。全段で同じ表を使う。次の和は前段の正の項を次段の負の項で打ち消すと非正である。
\[
 \sum_i A\big[ U(t+\omega,\omega)\phi_i^2-U(t,\omega_-)\phi_{i-1}^2\big]\le0.         \tag{F5}
\]
終点で \(\phi_m=0\)。正の幅では
\[
 p=U(t+\omega,\omega)/\omega,\qquad p_-=U(t,\omega_-)/\omega
\]
とし、対称行列を左上、右上、右下の順に書く。(F5) を (F3) の下界に加えることは、各行列に
\[
 \left(\frac{ap}{Z^2},\frac pZ,\frac{p-p_-}{a}\right)                              \tag{F6}
\]
を加えることに等しい。最後の段では \(y_i=-\delta x_i\) なので、(F6) は \(-ap_-x_i^2/Z^2\) に限って使う。幅0では (F5) のその段は0であり、\(y_i=0\) だから (F6) の左上を0とするだけでよい。\(A>0\) なので最後の段は正幅である。


## 3　単一段の下界

(S5),(S6) の \(B_i(t),V_i(t)\) の引数はここから通常の引数に戻す。
\[
 B_i(t)=B+Jt+\sum_h\frac{c_h t^2}{1-\kappa_h t},\quad
 T=\sum_h c_h,\qquad V_i(t)=K(1+r-P(1-t))+d B_i(t).
\]
\(c_h\ge0,\ 0\le\kappa_h\le k_0<1\)。具体的な上限 \(k_0\) は [前後の評価](BOUNDS.md) で定める。以下 \({\cal D}=(1-t)\partial_t,\ {\cal G}=(E_g,G_g,H_g)\) は (S6) の記号。

まず、(S6) の \(\Delta_i\) にある終端量を直接微分で消す。\(d\) を独立に固定して
\[
 H_m^{\rm obs}=\sum_j h_j V_j(0),\qquad
 \partial_{a_i}H_m^{\rm obs}=D_i^{\rm end}+P_i^*
\]
となることは [式 (W2) の直後](../wide/FORMULAS.md) の一次微分に \(w_i=1\) のみを入れれば従う。一方、\(j>i\) に対し \(p_j=q_{j-1},\ v_j=1-bu_j\) とすると
\[
 V_j(0)= V_i(v_j)+d g_i(t_j)+d\sum_{i<h<j}g_h(1-P_{j-1}/P_h).
\]
従って直接計算は
\[
\begin{aligned}
 \partial_{a_i}H_m^{\rm obs}
 ={}& V_i(0)/q +\sum_{j>i}h_j\left[
 -V_j(0)/p_j+u_jV_i'(v_j)+d\,\frac{qt_j}{(Z-at_j)^2}\right.\\
 &\hspace{34mm}\left.
 -d\sum_{i<h<j}\frac{a_h(1-P_{j-1}/P_h)}
                   {(q_h-a_h(1-P_{j-1}/P_h))^2}\right].
\end{aligned}                                                                         \tag{F7}
\]
最後は後段の分母の変化を表す非正の項。さらに (S6) に戻すと \({\cal D}V_i(v_j)/b=u_jV_i'(v_j)\) が打ち消し合う。この後で最後の非正の項を捨てると、\(D_i\) は次の行列以上である。
\[
 D_i^0+d\sum_{j>i}h_j{\cal G}(t_j)+\Omega{\bf1}{\bf1}^{\mathsf T},                    \tag{F8}
\]
\[
 b\Omega=2K+\sum_{j\le i} h_j B_j(0)-V_i(0)/q+
 \sum_{j>i}h_j\left[B_j(0)+V_j(0)/p_j
              -\frac{dqt_j}{(Z-at_j)^2}+\frac{a^2}b{\cal D}^2V_i(v_j)\right].
\]
\(D_i^0\) は (S5) そのもの。任意の2行2列対称行列の大小には二次形式の順序を使う。

\(l_0^{\log}=\log(q/r),\ \sigma=l_0^{\log}-\sum_{h<i}a_h/q_h\) とおき、
\(t_j\le T_*\) とする。[前後の評価](BOUNDS.md) で示すように、次で十分である。
\[
\begin{gathered}
 Y_*=a+bT_*,\quad W_*=(1-k_0Y_*)^{-1},\quad
 R_*=Y_*W_*(1+W_*),\qquad D_*=\frac q{(Z-aT_*)^2},\qquad I_*=\frac l{ZQ},\\
 b\Omega\ \ge\
 l_0^{\log}+\sigma+(\delta-dD_*)S\\
 \quad+K\left[1+\frac{s-1+P}{q}+(1+r/2)H-l/2-a^2 PN\right]\\
 \quad+B\left[a/q+H-d(1/Q+\delta/q)\right]
 +J\left[a(H+d I_*)+bS-d a^2 N\right]-d T R_*a^2 N .
\end{gathered}                                                                          \tag{F9}
\]
ここで \(T\) は過去の極の係数の和、\(T_*\) は未来の引数の上界である。末段では \(l=H=S=N=T_*=0\)。

## 4　有限個の頂点で十分な理由

[前後の評価](BOUNDS.md) で次の範囲と凸包を証明する。領域全体の変数のうち、ここで連続のままにしておくのは \((r,A,t,\omega)\) の4個だけである。

* \(K,d,P\) は各々の区間を使う。一つの箱に対して \(T_*,k_0,R_*\) などの上界は別に決め、これらの3個とは独立に使う。
* \(H\) は区間、\(S=\lambda(l-ZH)\) と書き \(\lambda\) も区間、\(N=H-S\)。末段でないとき、\(\sum_{j>i}h_j{\cal G}(t_j)\) は \(H{\cal G}(0)+S G\) の形で、\(G\) は4頂点の凸包から取れる。
* \(\sigma\) は区間、\(B,J,T\) は \(\sigma\) のアフィン関数を両端とする区間。\(T\) は下端0、\(\sigma=0\) では上端も0。さらに (S5) にある極の寄与を \(dT\) 倍の一つの行列にまとめる。その行列の成分は各々 \(\kappa_h\in[0,k_0]\) を入れた区間で覆えばよい。\(T=0\) の場合は寄与0。

(F8) に (F9) を使った行列から \(J_i^{\rm loss}\)、(F4)、\(\frac1{16}I_2\) を引き、(F6) を加えたものを \(M_i\) とする。任意の固定ベクトルに対するこの二次形式を考える。各独立な変数を一つずつ動かせば、(F4) の負の平方を除きアフィンである。負の平方についても \(P,H,\lambda\) のどれか一つだけを動かせば凹、\(K\) についてはアフィンである。従って最小値を下から押さえるには各変数の端だけ調べればよい。\(B,J,T\) は先に端を選び、その後で \(\sigma\) の端を選ぶ。前後の実際の履歴で頂点の組合せを実現できる必要はない。

[計算の証明](VERIFY.md) は
\[
 \begin{cases}
 M_i\succ0,&i<m,\\
 (1,-\delta) M_i (1,-\delta)^{\mathsf T}>0,& i=m
 \end{cases}                                                                            \tag{F10}
\]
を示す。幅0の場合は左上が正であることだけを使う。(F3) から (F6) の処理を行い (F10) を足せば、少なくとも一つの \(z_i\) が非零のとき (F2) が得られる。もし全て0なら \(\dot a_i=0\)、\(\epsilon=0\) より先頭に付けた \(\dot X\) も0。よって対象の非零方向では常に狭義不等式である。□

## 5　今回の結論と残る問題

対数座標での実対称ヘッセ行列を \(\mathscr H\)、(F1) の独立な行をまとめた行列を \(F_0\) とする。列が \(\ker F_0\) の基底である \(V\) と \(F_0 W=I\) を満たす \(W\) を選べば、非正固有値の個数は
\[
 W^{\mathsf T}\mathscr H W-
 (V^{\mathsf T}\mathscr H W)^{\mathsf T}
 (V^{\mathsf T}\mathscr H V)^{-1}(V^{\mathsf T}\mathscr H W)
\]
のそれに一致する。これは (F2) と平方完成から直ちに出る。従って残る符号判定は最大3次の行列である。その成分には低次元に残らなかった方向を最適化する効果が入り、単に三つの方向の二階微分を調べるだけでは代用できない。領域全体でのこの行列の正値性、及び残差を含む条件 (b) はこの定理の主張に含まれない。

