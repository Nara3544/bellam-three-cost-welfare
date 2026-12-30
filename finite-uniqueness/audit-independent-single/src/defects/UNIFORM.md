# 192段以上　モーメントの行列積を二度微分する

[定理25](PROOF.md) の一括側。ここで扱う行列の次元は段数に依存しない。使う \(D=10\) は非根での多項式の次数、\(n=D+3=13\)。以下 \(a=a_i,\ q=q_{i-1},\ Z=q_i,\ \delta=a/Z\) と略記する。

## 1　有限次元の同次系

[定理25 (D4),(D5)](PROOF.md) で \(M_1\) を消去した列を
\[
 Y_i=(1,Q,H_i,M_{i,2},\ldots,M_{i,D},G_i)^\top,\qquad
 Y_{i-1}=\mathcal A(q,a)Y_i,\qquad Y_m=(1,Q,0,\ldots,0)^\top
\]
とする。初めの二つの成分は不変。\(H,G\) の行は
\[
       H^-=(a/q-a)+\delta Q+(1-a)H+\sum_{j=2}^D\delta^j M_j ,
       \qquad G^-=G+a(1-Z)+aQ-aZH.
\]
\(2\le l\le D\) の行では
\[
 \begin{aligned}
 b_j&=\mathbf1_{j\le l}{l\choose j}a^{l-j}(1-a)^j+
           a^l\sum_{0\le h\le l,\ h<j}(-1)^h{l\choose h}\delta^{j-h},\\
 M_l^-&=-Zb_1+b_1Q+(b_0-Zb_1)H+\sum_{j=2}^D b_jM_j .
 \end{aligned}                                                  \tag{U1}
\]
特に \(b_0-Zb_1=(1-a)a^{l-1}(a-lZ)\)。生成行列 \(B(q)=\partial_a \mathcal A(q,0)\) は初めの二つの行が0で、他の行の作用は
\[
  (BY)_H=(1+Q)/q-1-H,\quad
  (BY)_2=2(Q-q(1+H)-M_2),\quad
  (BY)_j=j(M_{j-1}-M_j)\ (j\ge3),\quad
  (BY)_G=1+Q-q(1+H).
\]
成分を表す下添字 \(2,\ldots,D\) は各次数であり、コードではこれらの添字に1を加える。初めの成分が1でない列には、式の定数項をその成分に掛ける。

幅を動かすと \(q,Z\) も動く。二種類の微分を
\[
  D_a X=\partial_a X-XB(Z),\qquad
  D_q X=\partial_q X+B(q)X-XB(Z)
\]
とする。両者は可換である。右側の \(B(Z)\) はいずれの偏微分でも同じ \(B'(Z)\) を生じ、左側の \(B(q)\) は \(a\) に依存しない。次の行列を使う。
\[
 R=\frac{D_a\mathcal A}{a},\quad
 S=\frac{qD_q\mathcal A}{a^2},\quad
 E=D_a^2\mathcal A,\quad
 F=\frac{qD_qD_a\mathcal A}{a},\quad
 J=\frac{q^2D_q^2\mathcal A}{a^2}.                             \tag{U2}
\]
\(J\) はコードの T。分母の \(a\) は式を整理してから評価する。

[collect.py](collect.py) は単項式 \(Z^i\delta^j(1-\delta)^l\) の係数を整数として計算する。\(q=Z(1-\delta),a=Z\delta\) で
\[
 \partial_a=\partial_Z+\frac{1-\delta}Z\partial_\delta,\qquad
 \partial_q=\partial_Z-\frac{\delta}Z\partial_\delta .
\]
同じ \(Z\) の次数ごとに最小の \((1-\delta)\) のべきをくくり、残りを二項展開して加算する。\(F\) の微分の順序を変えた169成分が一致し、最終的に (U2) の全10,165項で \(-2\le i\le11,\ 0\le j\le20,\ -1\le l\le0\) になることを確認する。[出力](../logs/defects_collect.txt) と [区間評価](compact.hpp) を参照。これで幅の下限に0を含む箱でも評価可能になる。証明用の計算で係数の近似や微小幅での差分は使わない。

## 2　変分の正確な式

\(\eta_i=\dot q_i,\ z_i=(w_i,y_i)^\top,\ y_i=a_i\eta_{i-1}/q_{i-1}\)。\(P_i(z)=w_i R_i+y_i S_i,\ B_i=B(q_i)\) と略記する。この節だけ \(P_i(z)\) は行列の一次結合であり、幅の積 \(P_i\) と区別する。動く節点で
\[
 U_i=\dot Y_i+\eta_iB_iY_i,\qquad V_i=\dot U_i+\eta_iB_iU_i .
\]
\(\eta_i=\eta_{i-1}+w_i\) を用いて積を微分すると
\[
 \begin{aligned}
 U_{i-1}&=\mathcal A_i U_i+a_i P_i(z)Y_i,\\
 V_{i-1}&=\mathcal A_i V_i+2a_iP_i(z)U_i+
                   (w_i^2 E_i+2w_i y_i F_i+y_i^2 J_i)Y_i .         \tag{U3}
 \end{aligned}
\]
実際、一次の源は \((w_iD_a+\eta_{i-1}D_q)\mathcal A_i\)、二次の源はこの作用素の二乗で得る。割った式の \(y_i\) を定数として微分したのではない。末端では標準基底を \(e_H,e_G,e_Q\) として
\[
 U_m=\epsilon W_m,\quad W_m=e_Q+e_H/Q+e_G,\qquad
 V_m=-\epsilon^2 e_H/Q^2 .
\]
ここでの \(W_i\) は応答の列であり、[行の再帰](PROOF.md) の関数 \(W_i(t)\) と異なる。\(W_{i-1}=\mathcal A_iW_i,\ u_i=U_i-\epsilon W_i\) とおけば、\(u_m=0\) で \(u_i\) には (U3) の第一式と同じ源だけが残る。

前からの行を
\[
 \lambda_0=d e_H^\top-K e_G^\top,\quad \mu_0=e_H^\top,\qquad
 \lambda_i=\lambda_{i-1}\mathcal A_i,\quad\mu_i=\mu_{i-1}\mathcal A_i
\]
とする。\(\lambda=\lambda_{i-1},\ \mu=\mu_{i-1}\) と略し、
\[
 \begin{aligned}
 L_i&=(1/(1-a_i),0),\qquad \ell=\sum_i a_i L_i z_i,\\
 M_i&=(\mu R_iY_i,\mu S_iY_i),\qquad
 N_i(v)=(\lambda R_i v,\lambda S_i v).
 \end{aligned}
\]
\(M_i\) は行でありモーメント \(M_{i,j}\) と区別する。(U3) より \(u_{0,H}=\sum_i a_i M_i z_i\)。次を定義する。
\[
 \begin{gathered}
 h=1+H_0,\quad N=(1+Q)/r-h,\quad b=W_{0,H},\quad
 t=r/(1+r),\quad d_r=-Ct,\quad d_*=d-Kr,\\
 c_r=d_r+d_*,\quad c_e=C-1,\qquad
 C_{r,i}=(-Cht-CN)L_i+c_r M_i,\qquad
 C_{e,i}=C(h+b)L_i+c_e M_i+N_i(W_i),\\
 J_{rr}=Ch(t^2-1/(1+r)^2)+d_*((1+Q)/r^2-N)+KN-2d_rN,\qquad
 J_{re}=-Cht-d_*/r-c_e N+c_r b,\\
 J_{ee}=Ch-\lambda_{m,H}/Q^2+2c_e b .
 \end{gathered}
\]
すると
\[
\begin{aligned}
 \ddot{\widetilde T}_K
  &=J_{rr}\rho^2+2J_{re}\rho\epsilon+J_{ee}\epsilon^2
       +Ch\ell^2+2C\ell\,u_{0,H}\\
  &\quad+\sum_i z_i^\top
   \begin{pmatrix}
     Ch/(1-a_i)^2+\lambda E_iY_i&\lambda F_iY_i\\
     \lambda F_iY_i&\lambda J_iY_i
   \end{pmatrix}z_i\\
  &\quad+2\sum_i a_i\{\rho C_{r,i}+\epsilon C_{e,i}+N_i(u_i)\}z_i .
\end{aligned}                                                   \tag{U4}
\]
和の中の \(\lambda\) は段ごとに変わる。確認には
\[
 \begin{aligned}
 \dot d&=d_r\rho+c_e\epsilon+C\ell,\\
 \ddot d&=C\{(-t\rho+\epsilon+\ell)^2-\rho^2/(1+r)^2+
                                       \textstyle\sum_i w_i^2/(1-a_i)^2\},\\
 \dot H_0&=U_{0,H}-\rho N,\quad
 \ddot Y_0=V_0-2\rho B_0 U_0+\rho^2(B_0^2-B'(r))Y_0
 \end{aligned}
\]
を \(h\ddot d+2\dot d\dot H_0+\lambda_0\ddot Y_0\) に代入する。\(\lambda_0 B_0 U_0=d_*(\epsilon/r-U_{0,H})\)、\(\lambda_0(B_0^2-B'(r))Y_0=d_*((1+Q)/r^2-N)+KN\)。さらに \(\lambda_0V_0\) を (U3) で展開すると (U4) になる。以下はこの恒等式の区間下界である。

## 3　係数の囲い

幅上限を \(\alpha\)、相対幅上限を \(\beta\)、全体の対数誤差 \(\sum_i(-\log(1-a_i)-a_i)\) の上限を \(\bar x\) とする。実装は [moments.hpp](moments.hpp)。両端の一次制約を確定した後に以下を使う。

### 3.1　行の高次係数

\(\lambda,\mu\) のいずれについても、\(G\) の係数は \(-k\) のまま変わらない。ここでは一時的に \(k=K\) 又は0を表し、費用点数ではない。\(H\) の係数を \(L\)、高次の係数を \(l_j\) とし、
\[
                 D_*=\sum_{j=2}^{D}\omega^{j-2}|l_j|,\qquad \omega=6 .
\]
作用させる列 \(v\) は最初の二成分が0なので
\[
 \left|\lambda v-Lv_H+k v_G\right|
       \le D_*\max_{j\ge2}\omega^{2-j}|v_j|
\]
であり、\(\mu\) でも同様。ここで \(v_j\) は次数 \(j\) の成分。(U1) から
\[
 \begin{aligned}
  L^+&=(1-a)L+kaZ+\Delta,\qquad |\Delta|\le 2aZ D_*,\\
  D_*^+&\le
 \left(1+\frac{a^2(1+\omega)^2\delta}{\omega(1-\omega\delta)}\right)D_*+
                    |L|\frac{\delta^2}{1-\omega\delta}.               \tag{U5}
 \end{aligned}
\]
第一式には \(|(1-a)a^{j-1}(a-jZ)|\le 2aZ\omega^{j-2}\) を使う。第二式では \(G\) 行からの寄与は0。次数 \(l\ge2\) の行に対し第一枝の重み付き絶対和を \(\omega^{l-2}\) で割ると高々 \((1-a+a/\omega)^l\le1\)。第二枝の同じ量は高々
\[
 \left(\frac{a(1+\omega)}{\omega}\right)^l
       \frac{\omega\delta}{1-\omega\delta} .
\]
これは (U1) で二項係数を正に置き換え、各 \(h\) からの \(\sum_{j>h}\omega^j\delta^{j-h}\) を無限まで足した結果。\(l=2\) で置き換えて (U5) を得る。

\(p=q-r\)。過去の \(D_*\) が \(D_0\) 以下の場合、\(\lambda\) には
\[
 L\in d e^{-p}+K\{r(1-e^{-p})+p-1+e^{-p}\}
     +[0,K\alpha p]+[-1,1]D_0 p(q+r+\alpha) .                   \tag{U6}
\]
これは [一括側 (11)](../TAIL.md) と同様に、\(\Delta=0\) の更新と連続式の一段の差が \(Ka^2-(a+e^{-a}-1)(d+K(1-r))e^{-p}\in[0,Ka^2]\) であること、\(\sum_{Z\le q}2aZ\le p(q+r+\alpha)\) による。必要な符号 \(2K>d+K(1-r)\) は区間で確認する。\(\mu\) では \(k=0\) なので
\[
             L\in e^{-p-[0,\bar x]}+[-1,1]D_0p(q+r+\alpha).
\]

\(D_*\) の初期値は0。\(\delta\le\log(Z/q)\) のため、(U5) の同次係数の積は
\[
            \exp\left(\frac{\alpha^2(1+\omega)^2\log(Q/r)}
                                  {\omega(1-\omega\beta)}\right)
\]
以下。試験上限を \(\lambda,\mu\) に対しそれぞれ二進数の .05, .13 とし、(U6) などで \(L\) を囲う。非同次項を \(a\cdot a |L|/(q^2(1-\omega\beta))\) で押さえて [長方形和](../TAIL.md) §2 を作り、上の積を掛けても全和が試験上限未満であることを確認する。初めて試験上限に達する時点を仮定すればその直前までの囲いから矛盾する。各節点までの部分和を用い \(D_0\) と \(L\) をもう一度狭める。

### 3.2　状態と末端の応答

この項のモーメント評価は、最後の誤差を加えるまで射影を施さない真の正測度について行う。引数の上限は
\[
                 \tau(z)=1-\exp(-(Q-z)-\bar x).
\]
\(Y\) の \(H,E,M_2\) は [連続比較](../SCALAR.md) と [一括側 §4](../TAIL.md) の評価を使う。\(j\ge3\) では、二乗のコーシー不等式から続くモーメント比の非減少性と引数の上限で
\[
            M_{j-1}\frac{M_2}{E}\le M_j\le\tau M_{j-1}.
\]
\(E=0\) なら正次数は全て0。比の下限には二次の下限を一次の上限で割った値を用い、一次の上限が0なら下限も0にする。

応答 \(W_i\) の \(H\) と次数 \(j\) の成分は、末端の \(t=0\) の質量 \(1/Q\) を非根の二本の枝だけで戻した測度のモーメントである。実際、根からの源を0にして (D4) を転置し、その質量で積分した \(z+t\) の値は1のまま変わらない。従って一次は \(W_1=1-zW_H\)。\(G\) 成分は (U2) の全行列で列が零なので不要。\(W_H\) は
\[
       W_H^-=(1-a)W_H+a/Z+\delta^2 \nu_W(t^2/(1-\delta t)).
\]
比較する関数は
\[
 c(z)=\partial_Q H_c(z,Q)
  =\frac{1+H_c(z,Q)+e^{z-Q}/Q}{1+Q}
  =\frac{e^{z-Q}}Q+\int_z^Q\frac{e^{z-v}}v\,dv .
\]
\(c(z)\le1/z,\ c'(z)=c(z)-1/z\le0\)。一段の更新で \(c\) を入れてから \(c(q)\) を引いた差は
\[
 (1-a-e^{-a})c(Z)+\frac aZ-\int_0^a\frac{e^{-s}}{q+s}\,ds+
                   \delta^2\nu_W(t^2/(1-\delta t)).
\]
よって下限は \(-a^2(c(Z)+1/(qZ))/2\)、上限は \(a^2/(2Z)+a^2\tau(q)/(qZ)\)。第二項と積分の差は、下に評価するとき \(e^{-s}\le1\) と \(1/(q+s)-1/Z\le(a-s)/(qZ)\)、上に評価するとき \(e^{-s}\ge1-s\) と \(q+s\le Z\) を使う。最後は \(W_1\le1\) と \(1-\delta t\ge q/Z\) による。過去の差の係数は \(1-a\in[0,1]\) なので、\(y=Q-z,\ v=\alpha y/(zQ)\) で
\[
 c(z)-\tfrac12(v+\alpha y c(z))\le W_H(z)
             \le c(z)+\tfrac12\alpha\log(Q/z)+\tau(z)v .           \tag{U7}
\]
実際、\(\sum a/(qZ)=1/z-1/Q\)、\(\sum a/Z\le\log(Q/z)\) による。
\(W_1^2/W_H\le W_2\le\tau W_1\) から、\(Y\) と同様に \(j\ge3\) で \(W_j/W_{j-1}\in[W_2/W_1,\tau]\) を使う。零の扱いも同様。**支持の上限は比の上限だけに使う**。最後に \(Y,W\) の \(H\) および2次以上の成分の各々に [打切りの評価](PROOF.md) §3 の \([-10^{-8},10^{-8}]\) を加えて、射影後の量を囲う。

## 4　段をまたぐ誤差の評価

### 4.1　局所のエネルギー

[balance.hpp](balance.hpp) は (U4) の \(J_{rr},J_{ee}\) と、各局所行列の左上成分から \(b_*=2+1/128\) を引く。これで (D8) の誤差を吸収した上で (D1) の下限を引いた。残る局所行列の成分を \(e,g,h_2\) と呼ぶ。ここから [一括側 §5](../TAIL.md) の部分和を使う。非正の連続区分線形関数 \(\Theta\) により
\[
  A_i=\begin{pmatrix}
      e-a\Theta(Z)&g-q\Theta(Z)\\
      g-q\Theta(Z)&h_2-q^2(\Theta(Z)-\Theta(q))/a
  \end{pmatrix}.
\]
差し引いた項の合計は \(\sum_i a_i(\Theta(q_i)\eta_i^2-\Theta(q_{i-1})\eta_{i-1}^2)\)。非減少の幅と非正性から、これは \(-M_*\epsilon^2\) 以上で \(M_*=\sup_{Q}[-\alpha\Theta(Q)]\)。[格子](../uniform.hpp) の theta で値を選び、matrix で全ての通過区画を考慮して再評価する。正の両対角と正の行列式を検査する。

\(X^2=\sum_i z_i^\top A_i z_i\)。行の列 \(v=(v_i)_i\) に対して
\[
  \sum_i a_i |v_i z_i|\le \mathcal N(v)X,\qquad
  \mathcal N(v)^2=\sum_i a_i^2 v_i A_i^{-1}v_i^\top .
\]
区画に長方形を置くときの高さは \(a_i v_i A_i^{-1}v_i^\top\) である。左端と幅の各小箱ごとに、逆行列の式を [一括側 §5](../TAIL.md) の二種類で評価して交差する。その小箱から届き得る全区画に上限を配り、区画ごとに最大を取った非負の区分定数を \(f_v(s)\) とする。従って \(\mathcal N(v)^2\le\int f_v(s)\,ds\)。定義域は \(r^-\) から \(Q^+\) までの小箱全体。各段の \(v_i\) を独立に選んだ上限でもよく、ある段以降の和には対応する後方の積分だけを用いられる。

### 4.2　途中の応答

\(u_i\) の初めの二つの座標は0。\(G\) の成分は以後用いない。比較する源の行を
\[
 B_{H,i}=((R_iY_i)_H,(S_iY_i)_H),\qquad
 B_{j,i}=((R_iY_i)_j,(S_iY_i)_j)\quad(2\le j\le D)
\]
とし、高さ \(f_H=f_{B_H},\ f_M=\max_j f_{B_j}\) を使う。\(n_H(s),n_M(s)\) をそれぞれ \(s\) 以降のこれらの高さの積分の平方根とする。\(X>0\) の場合、各実際の段の区間 \([q_{i-1},q_i)\) 上に
\[
             U_H(s)=|u_{i,H}|/X,\qquad
             U_M(s)=\max_{j\ge2}|u_{i,j}|/X
\]
を置く。実際の範囲外では0とする。右の節点での値を置くことが重要である。(U3) を末端から展開すると
\[
 \begin{aligned}
 U_H(s)&\le n_H(s)+\int_s^{Q^+}\frac{\alpha}{v^2}U_M(v)dv,\\
 U_M(s)&\le n_M(s)+\int_s^{Q^+}\left\{2(v+\alpha)U_H(v)+
                          \frac{4\alpha^2(1+\beta)}v U_M(v)\right\}dv .
 \end{aligned}                                                   \tag{U8}
\]
具体的には、段 \(i\) の右節点での応答にはその段より後の源しか入らない。各源の絶対値和は前項の不等式で \(n_H X,n_M X\) 以下。\(H\) 行が \(H\) を伝える係数は \(1-a\le1\)、高次からの絶対和は \(\sum_{j=2}^D\delta^j\le a^2/(qZ)\le\int_q^Z\alpha/v^2\,dv\) である。次数 \(l\ge2\) の行の \(H\) 係数の絶対値は \(2aZ\) 以下。高次からの絶対和は (U1) より
\[
           1+(2a)^l\delta/(1-\delta)\le 1+4a^3/q .
\]
最初の1は最大値の同次伝播に使い、残りを足す。\(v\in[q,Z]\) なら \(Z\le v+\alpha,\ v\le(1+\beta)q\) なので (U8) が出る。これには \(u_i\) のある次数と次の段の同じ次数が最大になるという仮定は要らない。

長さ \(\Delta\) の区画ごとに右から計算する。(U8) の三つの係数の区画上限を \(m_0,n_0,k_0\) とし、区画左端の \(n_H,n_M\) に処理済みの右側の積分上限を足した値を \(p,z\) とする。未処理のこの区画での上限 \(L,V\) について
\[
       L\le p+\Delta m_0 V,\qquad
       V\le z+\Delta(n_0 L+k_0 V).
\]
\(1-\Delta k_0-\Delta^2m_0n_0>0\) を確認して
\[
     V^+=\frac{z+\Delta n_0p}{1-\Delta k_0-\Delta^2m_0n_0},
                  \qquad L^+=p+\Delta m_0 V^+
\]
を上界として右側の積分上限を更新する。実装は積分と係数も区間として計算する。区画中で段の一部しか使わない場合にも、全区画の長さを用いれば過小にならない。

### 4.3　最終の三変数

\(N_i(u_i)\) の寄与を三つに分ける。\(v_H=N_i(e_H),\ v_2=N_i(e_2),\ v_*=N_i(\sum_{j=3}^D t_j e_j)\) で、最後の係数は各々 \([-1,1]\) 全体を使う。対応する高さを \(f_{v_H}, f_{v_2}, f_{v_*}\) とし、
\[
   s_H=\int (L^+)^2 f_{v_H},\quad
   s_2=\int (V^+)^2 f_{v_2},\quad
   s_*=\int (V^+)^2 f_{v_*}.
\]
各段の長方形の上で \(L^+,V^+\) がそれぞれその段の右端の応答の絶対値を \(X\) で割った量を抑えるので、§4.1 を適用して
\[
       \left|\sum_i a_i N_i(u_i) z_i\right|
         \le X^2(\sqrt{s_H}+\sqrt{s_2}+\sqrt{s_*}) .
\]
\(X=0\) のときには全ての \(w_i,y_i\) が0で \(u_i=0\) なので、この式はそのまま有効である。

(U4) で \(Ch\ell^2\) を捨て、\(|\ell u_{0,H}|\le\mathcal N(L)\mathcal N(M)X^2\) を用いる。すると (D1) の左辺から右辺を引いた量は、\((|\rho|,|\epsilon|,X)\) の次の行列による二次形式以上になる。
\[
 \begin{pmatrix}
  J_{rr}-b_* & -|J_{re}| & -\mathcal N(C_r)\\
  -|J_{re}| & J_{ee}-b_*-M_* & -\mathcal N(C_e)\\
  -\mathcal N(C_r) & -\mathcal N(C_e) &
    1-2(C\mathcal N(L)\mathcal N(M)+\sqrt{s_H}+\sqrt{s_2}+\sqrt{s_*})
 \end{pmatrix}.
\]
区間の下端を使うか、行列を区間のままシュール補で2回消去する。プログラムでは \(|J_{re}|\) を絶対値の上限にして、残りを区間演算で消去する。三つのピボットが正で、三変数が同時に0なら元の方向も0なので (D1) が従う。

## 5　記録の読み方

[uniform.cpp](uniform.cpp) は \(m\ge192\) 共通の [停留点 §4](../STATIONARY.md) の収縮と [幅の評価](../WIDTH.md) を実行した後、\((r,A)\) の箱を分割する。各小箱で格子倍率の提案は \(1+1/512\)、幅を5分割した。非正の補助関数は [主証明の一括側](../TAIL.md) と同じ関数で提案し直す。既存の値の読み込みはない。許容される \(K\) 全体を使う。

[通常版](../logs/defects_uniform.txt) と [別処理系](../logs/mp/defects_uniform.txt) はどちらも深さ6の64小箱全てを覆った。relative は局所行列の \(1-g^2/(eh_2)\) の下限、pivot は最後の三変数の最終シュール補の下限を表す。前者は .09 を、後者は .017 を超える。どちらも固有値の近似や段数を有限とした外挿ではない。
