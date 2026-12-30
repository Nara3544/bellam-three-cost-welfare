# 補題 I で使う部分縮小

[ACTIVATION.md](ACTIVATION.md) §§1–2,5 の記号を使う。以下の値の比較は全て \(0\le v\le V\) の範囲で行う。低い正費用を徐々に費用0に移す比較は [uniform-activation §9](../bellam-three-cost-welfare/unified-k/general-lab/uniform-activation/PROOF.md) に基づく。ここでは係数を少し緩めて証明を短くする。

**主張。** \(L(B_0)\le MC\) と仮定すると
\[
 MC(1+W)\le cJ+\rho(1+W)L(B_0),\qquad
 c=1-\rho\min\left(1,\frac{w(1+R-b)}{1+R-z}\right).                            \tag{P1}
\]
特に、\(L=0\) は不可能である。\(J\le W L(M+z)\) と \(c\ge0\) から補題 I (11) も従う。\(J\) は縮小した重みで集計した \(\ell(v)\)。\(w=1/W\) は個別の重み \(w_v\) と区別する。

## 1　比較する売り手と上端

\(m_0=M/B_0=1-\rho\)。\(0<\tau<\min(1,\rho/m_0)\) に対して
\[
 \Delta=1-\tau m_0-(1-\tau)M/V,\quad
 \lambda=\rho/\Delta,\quad \xi=(1-\tau m_0)/\Delta,\quad
 \varphi=\tau(1-\tau m_0)/\rho,\qquad T(v)=V-\xi(V-v).
\]
\(\Delta>0,\ 0<\varphi<1\)。\(\tau\) をこの範囲で増やすと \(\varphi\) は0から1まで狭義増加する。\(T(B_0)=\lambda B_0\) である。低い正費用を \(\lambda d_l\) に、質量を \(\tau p_l\) にし、残りの低い質量は0に置く。有効な費用を \(T(e_i)\) に移し、質量は保つ。全費用は順序を保ち \(V\) 未満である。変換後の量にはプライムを付ける。総質量は \(C\) のままで、
\[
 \begin{aligned}
 D'&=\xi D-(\xi-1)CV,&\quad \Delta(\xi-1)V&=(1-\tau)M,\\
 E'(T(v))&=\xi E(v)\quad(v\ge B_0),&
 E'(\lambda v)&=\lambda[(1-\tau)v+\tau E(v)]\ge\xi E(v)\quad(v\le B_0).
 \end{aligned}                                                               \tag{P2}
\]
最後は \(E(v)\le\rho v\) による。\(D'\) は \(D=CV-E(V)\) からも得られる。有効な費用について上端は \(T\) で移る。\(B_0\) の入札が有効な全費用に対抗できるため、\(B_0\) 以上の価格だけで決まり、その利益比較は共通の正倍率で保たれる。

低い正費用の上端には、利得が正のとき
\[
 \theta_l'(T(v))\ge\lambda\theta_l(x),\quad
 x=B_0+\varphi(v-B_0)\ \ (v\ge B_0),\qquad
 \theta_l'(\lambda v)\ge\lambda\theta_l(v)\ \ (v\le B_0)                           \tag{P3}
\]
が成り立つ。根を含む。高い側の \(v=B_0\) で \(d_l=B_0\) の項は使わない。

実際、低い費用の累積を \(1-A(y)\) とする。順位 \(l\) より前の価格 \(y\) が、低い後続費用 \(d\ge d_l\) の入札に価値 \(x\) で勝つか同点とする。\(e=d-y,\ \eta=A(y)-A(d)>0\) と書けば
\[
 e-(d A(d)-y A(y))\ge x\eta,\qquad e(1-A(y))\ge(x-d)\eta.
\]
変換後の価格 \(\lambda y\) が \(\lambda d\) に価値 \(U\) で同様に対抗するには
\(\lambda[e-\tau(d A(d)-y A(y))]\ge U\tau\eta\)
でよい。従って \((1-\tau)\lambda e\ge\tau\eta(U-\lambda x)\) で十分。低い側は \(x=v,\ U=\lambda v\) で自明。高い側では
\(e\ge(x-B_0)\eta=\varphi(v-B_0)\eta\)、
\(U-\lambda x=(\xi-\lambda\varphi)(v-B_0)\)、
\(\lambda\varphi=\tau\xi\)
により成立する。低い最後の費用は変換後も後続の有効な全入札に対抗できるので、これで十分である。

## 2　低い得点の比較

\(0<v\le B_0\) で \(n'(\lambda v)\ge n(v)\)。費用区間順の帰納法と (P3) より、まず
\(\ell'(\lambda v)\ge\tau\lambda\ell(v)\)。
ここで \(0\le\ell(v)\le L(B_0)\le MC<D\) である。raw が減らないためには (P2) より
\[
 D' E(v)\le\lambda(1-\tau)v(D-\ell(v))+\lambda\tau D E(v)
\]
で十分である。\(v\ge E(v)/\rho\) を用いれば
\(\Delta D'\le(1-\tau m_0)D-(1-\tau)\ell(v)\)
で足り、(P2) と \(\ell(v)\le MC\) によって成立。走行最大値の比較も従う。

\(v\ge B_0\) に対しては (P3) と低い得点の比較から
\[
 \Delta\ell'(T(v))\ge\rho[\ell(x)-(1-\tau)\ell(B_0)],
 \qquad x=B_0+\varphi(v-B_0).                                                   \tag{P4}
\]
実際 \(\tau(T(v)-\lambda d_l)=\lambda(x-d_l)-(1-\tau)\lambda(B_0-d_l)\) であり、引く項には \(n(\theta_l(x))\le n(\theta_l(B_0))\) を使える。\(d_l=B_0\) ではその項は0である。

## 3　木を移す比較

元の木の非根を \(v\ge B_0\) の組 \(h\) と \(v<B_0\) の組 \(l\) に分ける。\(W,J\) の各部分を添字 \(h,l\) で表す。組 \(h\) の点を \(T(v)\)、組 \(l\) を \(\lambda v\) に移す。親子の有効な辺の上端の移動と \(T(B_0)=\lambda B_0\) により、移した点はすべて許される得点引数である。新しい最大化点とは限らない。移した値で raw を使い、有効な子も同様に下から比較できる。

到着利得は全て \(\xi\) 倍。組 \(h\) の点では分母も \(\xi\) 倍なので重みが不変。組 \(l\) は末端で、分母が \(\xi E(v)\) 以上だから、その寄与は
\[
 \xi w_v E(v)\operatorname{raw}'(\lambda v)
 \ge w_v[\xi K E(v)-D'+\tau\lambda\ell(v)] .
\]
実際、\(D'\ge\tau\lambda\ell(v)\) は \(\Delta D'=(1-\tau m_0)D-(1-\tau)MC\ge\tau\rho MC\) による。

変換後の高値検査と元の (4) の \(\xi\) 倍を比べ、組 \(l\) の非負差では \(w_v\) を \(\tilde w_v\) に下げる。すると
\[
 \begin{aligned}
 CV\ \ge{}& \xi CV+\ell'(V)
  +\sum_h w_v[\ell'(T(v))-\xi\ell(v)+(\xi-1)CV]\\
 &+\frac{1-\tau}{\Delta}\sum_l\tilde w_v[MC-\ell(v)] .
 \end{aligned}                                                                  \tag{P5}
\]
新しい売り手の根では低い費用の項が0と限らないことが重要である。

## 4　係数の取り出し

\(g(y)=\ell(B_0+y(V-B_0))\)、組 \(h\) で \(y_v=(v-B_0)/(V-B_0)\) とおく。(P5) に \(\Delta\) を掛け (P4) を根にも適用して
\[
 \begin{aligned}
 \rho[g(\varphi)+\sum_h w_v g(\varphi y_v)]
 &\le(1-\tau m_0)J_h-(1-\tau)\mathcal D,\\
 \mathcal D&=MC(1+W)-J_l-\rho(1+W_h)\ell(B_0).
 \end{aligned}
\]
\(g(\varphi y)\ge\varphi g(y)\) が成り立つ。各利得は元の \(\varphi\) 倍以上、得点は上端の単調性で減らない。そのため
\[
 g(\varphi)\le(1-\varphi)
       \frac{(1-\tau m_0)J_h-\mathcal D}{\rho-\tau m_0}.                           \tag{P6}
\]
ここで \(1-\varphi=(1-\tau)(\rho-\tau m_0)/\rho\)。

\(\mathcal D\le m_0 J_h\) なら \(\mathcal D\le cJ_h\) である。そうでなければ (P6) の分数は \(\tau\) について非増加なので、\(0<y<1\) で
\[
                 g(y)\le(1-y)(J_h-\mathcal D)/\rho .
\]
\(y=0\) は別に扱う。上端が右で飛び下がる可能性があるので、右極限からの等号は用いない。

\(\tau=0\) で低い正費用を全て0にまとめ、有効な費用を同じ \(T\) で移す。このとき \(T(B_0)=\lambda B_0\)、有効な辺の上端比較は変わらない。(P5) は \(\ell'=0\) としてそのまま成立し、
\(MC(1+W)\le J_h+J_l\)
を得る。従って
\[
 J_h-\mathcal D\ge\rho(1+W_h)\ell(B_0)\ge\rho g(0).
\]
こうして境界の値も覆える。

組 \(h\) で和を取ると \(J_h\le \omega(J_h-\mathcal D)/\rho\)。
\[
 \omega=\sum_v\tilde w_v\frac{V-\hat v}{V-B_0}
       =\frac{1+R-z}{w(1+R-b)}>0
\]
は両組の総和であり、\(J_h-\mathcal D\ge0\)。よって
\(\mathcal D\le(1-\rho/\omega)J_h\le cJ_h\)。
最後に \(c\ge m_0,\ J_l\le W_l L(B_0)\) なので
\[
 MC(1+W)\le cJ_h+J_l+\rho(1+W_h)L(B_0)
          \le cJ+\rho(1+W)L(B_0).
\]
これで (P1) が示された。
