# 有限側　段数を引数にした一つの検証法

ここでは \(7\le m<192\) を扱う。段数ごとの専用補題や近似解の表を使わない。停留点の必要条件で箱を狭めた後、その**全生存箱の包**で正定値を再検査する。各箱だけで正定値を検査して箱間の一意性を仮定する手順ではない。

以下は1始まりの幅と0始まりの節点で書く。C++ の幅の配列だけは0始まりである。接頭長 \(p_i=q_i-r\)、残り \(Y_i=Q-q_i\)。記号のうち \(H_i,E_i,T_i,B_i\) は [SCALAR.md](SCALAR.md) の非根モーメントである。

## 1　逆数差から幅を囲う

[chart.hpp](chart.hpp) の変数を
\[
 X_i=q_{i-1}/a_i,\quad b_i=1/a_i-1/a_{i+1},\quad c_i=q_i b_i=1+X_i-X_{i+1}
\]
とする。\(i=m\) では \(X_m\) のみ。[補題 O](ORDER.md) と [補題 R](RATIO.md) により \(0<c_i<1\)。初期範囲 \(X_i\in[.01,10^6]\) は \(r>.015,\ a_i<.32,\ a_i>.046/m,\ Q<1.3\) から十分。定義に従い \(X_i,b_i,c_i\) の区間を交差させる。初期化には \(r(e^{iL/m}-1)\le p_i\le iA/m\)、\(a_i\le Y_{i-1}/(m-i+1)\)、\(a_i\ge p_{i-1}/(i-1)\)（\(i>1\)）などを使う。

### 絶対幅の逆数差

[mesh.hpp](mesh.hpp) の shape は \(b_i\) を使う。\(a_i=1/(y+\sum_{j\ge i}b_j)\)、\(y=1/a_m\) の正根を \(\sum a_i=A\) で求める。任意の試験点 \(w\) での左辺を \(s\)、\(B_i=\sum_{j\ge i}b_j\) とすると \(s/A\) は \((y+B_i)/(w+B_i)\) の重み付き平均。従って \(y\in w+(s/A-1)(w+[0,B_1])\)。また \(y\ge1/A\)。\(A\) 一定で
\[
 \partial_{b_j}a_i=-a_i^2\left(\mathbf1_{i\le j}-\frac{\sum_{k\le j}a_k^2}{\sum a_k^2}\right).
\]
接頭和は各 \(b_j\) に非増加、接尾和と \(x\) は非減少で、\(A\) を増せば各幅が増える。従って両極端の角で各累積和を評価できる。さらに
\[
 A/a_i=m+\sum_{j\ge i}b_jY_j-\sum_{j<i}b_jp_j
\]
で個別の幅も囲う。tighten は \(p_i+Y_i=A\)、\(q_i=r+p_i=Q-Y_i\)、隣接差・順序、および積と対数の両方による \(P_i\) を交差させる。

## 2　値および端点の誤差に対する補強

[SCALAR.md](SCALAR.md) (5) で \(f=1,t,t^2,t^3\) を使うだけでもモーメントは囲える。第2の枝で生じる新しい引数は \(a(1-t)\in a[P_m/P_i,1]\)。さらに \(E_i=Y_i-q_i H_i,\ E_i^2\le H_i T_i,\ T_i^2\le E_i B_i,\ T_i\le\tau_i E_i,\ B_i\le\tau_i T_i\) を使う。

### 接尾部

幅 \(a=a_i,\ q=q_{i-1},\ Z=q+a,\ \delta=a/Z=1/(X_i+1),\ g=a^2/(qZ)=1/(X_i(1+X_i))\)。[SCALAR.md](SCALAR.md) (6) で
\[
 \frac{e_i}{g}=(1+Q)((1+q)\omega+q\omega_1)-Q-qZ(1+H_c(Z))w_0+(1-\delta)\nu_i(t^2/(1-\delta t)),
\]
\[
\begin{aligned}
 \omega&=\int_0^1 \frac{t}{1-\delta(1-t)}dt
        =\sum_{j\ge0}\frac{\delta^j}{(j+1)(j+2)},\\
 w_0&=\int_0^1 (1-e^{-at})/a\,dt,\\
 \omega_1&=\int_0^1\frac{(1-e^{-at})/a-t}{1-\delta(1-t)}\,dt
      =\sum_{j\ge0}\delta^j\sum_{l\ge1}(-a)^l\frac{j!}{(j+l+2)!}.
\end{aligned}
\]
二つ目の和はベータ積分による。[defect.hpp](defect.hpp) は \(j=8\) の後で、\(\omega\) の剰余を \(\delta^9/[110(1-\delta)]\) 以下、\(\omega_1\) の剰余を \([-a\delta^9/(1320(1-\delta)),0]\) に囲う。内側の交代級数は、括り出した \(-a/((j+1)(j+2))\) の後で分母 \(j+3,\ldots,j+7\) を使い、次を \([0,1/(j+8)]\) とする。\(w_0=\sum_{j\ge0}(-a)^j/(j+2)!\) も同様。積分の最後は
\[
 \nu_i(t^2/(1-\delta t))\in T_i+\delta B_i/[1-\delta[0,\tau_i]]
\]
を用いる。

\(G_c-G\) は
\[
 \Gamma=\sum_i\left\{a_i q_i \xi_i+\int_0^{a_i} t\,Z_c(q_{i-1}+t)\,dt\right\},\qquad
 Z_c(s)=H_c(s)-E_c(s).
\]
これは \(E_c'=-Z_c\) を使う。\(Z_c' = H_c'+ Z_c\le0\) は \(H_c'\le-1/s,\ Z_c\le(Q-s)/s\) から従う（\(Q-s\le A<1\)）。\(Z_c''=2H_c'+Z_c+(1+Q)/s^2\)。積分を \(a_i^2/2\) で割った値は、両端の \(Z_c\) の間かつ \(Z_c(q+2a/3)+(a^2/36)[Z_c'']\) 内にある。重み \(2t/a^2\) の平均と分散を使った。

### 接頭部

\(U_i=R_i(0),\ V_i=\int_0^1(1-t)D_i(t)\,dt\)、\(U_c\) は [TAIL.md](TAIL.md) (11) の比較行。\(e^R_i=U_i-U_c(q_i),\ e^L_i=e^R_i/q_i-V_i\)。\(D\) の入力行の非根範囲を \([D]=D_{i-1}([0,\tau_{i-1}])\) の囲いとする。これは \([0,a]\) を含む引数範囲である。\(D\) の全区間上の囲いも持つ。同次項は必要な範囲で、源に現れる \(D(as),R(as)\) は非根範囲で評価する。\(s\ge P_m/P_i\) なら \(1-(t+as)=(1-a)s\ge P_m/P_{i-1}\)。正の \(R(as)\) と \(a/q\le u/r\) はこの局在化だけで使う。

\(w=(a+e^{-a}-1)/a^2\in[1/2-a/6,1/2-a/6+a^2/24]\)、
\(F=K-(d+K(1-r))e^{-(q-r)}w\)。前行の添字を省略、更新後に \(+\) を付ける。 \(R\) の更新、[一括証明](TAIL.md) (11)、[外側評価](SCALAR.md) (2) と \(W^+(1)=W(1)+aM(0)\) から
\[
\begin{aligned}
 e^{R+}&\in(1-a)e^R+a^2 F-(1-a)a(q+a/2)[D],\\
 V^+&\in V+gU-a(1-a/2+a^2/(2Z))[D],\\
 e^{L+}&\in e^L+\frac{a^2}Z(F+(1+Z)[D]/2)-\frac{1+q}{Z X_i}e^R-g U .
\end{aligned}                                                                     \tag{3}
\]
例えば \(L=U/q-V=W(1)-(1+q)W(0)/q\) には \(L^+=L+aK-(1+Z)(M(a)-M(0))\) が成り立つ。第2式で引く積分の重みは
\(((1-a)(q+t)+(1+Z)(a-t))/Z\ge0\) で、積分は表示の係数になる。ほかに \(U_i-K(q_i-1)\) の望遠和（[SCALAR.md](SCALAR.md) §4）も使う。

### 端点の三方程式

最初を \(u\)、最後を \(v\)、\(z=r+u,\ b=Q-v\)、\(\delta=u/z\)。次の二つを誤差変数として持つ。
\[
 w_2=\delta^2\nu_1(t^2/(1-\delta t)),\qquad
 w_3=2\delta T_1+\delta^2\nu_1(t^3(3-2\delta t)/(1-\delta t)^2).
\]
このとき \(W_u=\delta E_1+w_2\)、\(\nu_1(t/(1-\delta t)^2)=E_1+w_3\)。よって \(E_1=(Q-z(h-u/r-w_2))/(1-u)\)。\(h=1+H_c(r)+\xi_0\) とする。[end.hpp](end.hpp) で使う式は
\[
\begin{aligned}
 0&=h e^{A+x} z/(1-u)+d z/r^2+d(E_1+w_3)/z-K(1+E_1),\\
 0&=h(C/(1-v)-1)+(U_c(b)/b+e^L_{m-1}+vK)/(1+Q)-K,\\
 0&=1+Q+dh-K(G_c-\Gamma).
\end{aligned}                                                                     \tag{4}
\]
第1・第2式は [SCALAR.md](SCALAR.md) (8),(9)、第3式は目的値の等式。コードでは \(e^L\) の項を \((U_c(b)+z_8)/b-z_9\) と書いて \(z_8=0,\ z_9=-e^L\) を入れる。さらに [外側評価](SCALAR.md) (2) を全段について足した
\[
 K=(C-\sum_i a_iY_i M_{i-1}[0,a_i])/A+d/r
\]
とも交差する。

(4) は誤差変数も独立変数とする長方形で計算する。区間ヤコビ行列を \(J\)、中心での残差を \(f\) とすれば、全解の中心からの変位 \(y\) には \(0\in f+[J]y\)。平均値の積分公式による。最初の3列の中央行列の逆の近似を左から掛けて、それぞれの行で0を含むか検査し、係数が0をまたがない各成分について順に解く。左から掛ける数値行列は任意で、その逆の正確さに依存しない。中心値・微分・行列積・交差は全て区間で再評価する。


### 未計算の補助量の初期範囲

[mesh.hpp](mesh.hpp) の初期値にも包含が要る。[初期領域](BASE.md) と幅の順序から \(A<.97,\ r>.015,\ Q<1.3,\ P_i>1/3\)。実際、\(d<Kr\) より \(P_i\ge P_m=(1+r)/(1+r+A+d)>(1+r)/(1.97+5.55r)>1/3\) である。また \(a_i\ge r(e^{L/m}-1)>rL/m\)、\(r\log(1+A/r)\) は両変数で増加するので \(a_i>.015\log(23)/m>.046/m\)。\(0\le b_i\le1/q_i<67.2\)、\(0\le H_i,H_c(q_i)\le A/r<65\)、\(0\le W_a\le H_{i-1}\)、\(0\le B_i\le T_i\le E_i\le Y_i<1\)。従って \(|\xi_i|<80\)。\(0\le w_2,w_3<100\) は \(\delta<1,\ t\le .67\) と \(E_1<1\) から、\(|\Gamma|<10\) は (B3) と \(0\le E_c\le A\) から従う。

\(0\le U_i,U_c(q_i)\le Kq_i<6\) より \(|e^R_i|<10\)。曲率の非根範囲では [補題 R](RATIO.md) §2 の証明で \(u=.32,\ \sigma=1/3\) とできる。従って \(0\le D_i\le2K f(1/3)\cdot.32\log(Q/r)<32\)。全区間では同じ更新式で \(D(as)\) のみ非根の上限を使うと
\[
 D_i\le\sum_{j\le i} a_j
 \left[2K\frac{.32}{.015}(1+.32/.015)+32\frac{.32^2}{.015}\right]<5000 .
\]
従って \(0\le V_i\le2500,\ |e^L_i|\le10/.015+2500<3500\)。これらは最初の箱のための上限である。§5 の線分計算ではモーメントの初期範囲だけを使い、曲率は幅0の接頭部の厳密な値から計算し直す。

## 3　隣接差の更新

[補題 R](RATIO.md) §3 の \(f,g,L,C_x,C_z,\ldots\) を使う。幅 \(u,v\) の直前の \(R(0)\) を \(U\) とする。\(U>0\) が見えたとき
\[
 c=qZ/U,\quad k=Kc,\quad A_0=cCh/((1-u)(1-v)),\qquad \widehat f=Zcf,\quad \widehat g=cg
\]
で正規化する。すると
\[
 c_i=\frac{\lambda(\widehat f)}{A_0+\lambda(\widehat g)}=\frac{N}{N+J}.
\]
ここで \(N=\lambda(\widehat f),\ J=A_0+\lambda(\widehat g-\widehat f)\)。分母の正性が確認できたときだけ使い、\(N,J\ge0\) も (R) と \(0\le c_i\le1\) から使える。

区間評価の具体式を記す。ハットの付いた傾きと \(e_x,e_z\) には \(c\) を掛ける。別の割差の同種の項も \(\widehat e\in c[D]/2\) でよい。\(x,y,z,l,V,w,B,s\) は補題 R での局所記号。\(R(x)=U-x(q+x/2)[D]\) はここでは包含の意味で書く。
\[
\begin{aligned}
 \widehat L&=c(R(x)/(q+x)-l e_x)/w,\quad
 \widehat N=\widehat L-l(\widehat L+\widehat e_z)/w,\qquad
 \widehat Y=c R(y)/(q+y)^2,\\
 \widehat J&=k-vs\,c(R(y)/(q+y)-vs\,e_{yz})/w,\\
 \widehat f&=\frac{Zt^2}w(\widehat L+\widehat e_z)
 -\frac{Zs(t+vs)}{q+x}(\widehat L+\widehat e_x)-Zs^2\widehat L
 +\frac{Zts}V[(1+vt/V)\widehat J-v(\widehat Y-t\widehat N)].
\end{aligned}
\]
\(\widehat g-\widehat f\) は補題 R §4 の \(b=Z\) の下限式を使い、そこで省いた正確な項 \(s(1-u)t\,c[D]\) を戻す。すなわち \(M(x)-W'(T)=K-wL+l e_z+(T-z)\overline D_{zT}\)、\(T-z=(1-u)t\) の最後の項である。\(\widehat g\) も同じく \(b=0\) で計算できる。負の項の切捨てはせず、上下両側を囲う。根 \(t=1\) では \(\widehat g=1-u\widehat e_x/Z,\ \widehat f=\widehat g+\widehat e_z\)。

[moments.hpp](moments.hpp) は非根上の \(1,t,t^2,s,ts,s^2\) の積分を使う。例えば \(\nu(s(t+vs))=(E-T)+v(H-2E+T)\)。このような非負重みの残りの因子は \(0\le t\le\tau_{i+1}\) で区間評価する。[projected.hpp](projected.hpp) はさらに [二階変分](VARIATION.md) §4 の三次までの包含で同じ式を積分する。\(t^2-ts\) や \(sl-t^2\) を係数とする項は、重みの符号が変わり得る。簡易版ではそれぞれ正負に分け、三次版では各べきの係数を個別に囲う。一方の区間だけで足りる箱もある。\(b_i=c_i/q_i\) を §1 に戻す。

## 4　被覆の完了条件

[traverse.hpp](traverse.hpp) ではまず \(r,A\) を両端込みで二分し外側評価を行う。小箱になったら §1–3 を反復し、必要なら同じ二変数をまた二分する。ほかの全区間は親から引き継ぐ。不一致を示せた箱だけを除く。計算中止と除外は別扱いである。残った箱は小ささにかかわらず [locate.hpp](locate.hpp) で \(r,A,K,q_i,a_i,p_i,Y_i,c_i\) について最小下端・最大上端に併合する。\(c_i\) は幅の系の検査用である。最後の包が空なら異常終了する。\(r,A,q_i,a_i,p_i,Y_i\) は一次量なので二つの候補を結ぶ線分でもこの包に入る。

## 5　線分上での全行列の評価

[finite.hpp](finite.hpp) は上の一次量と \(K\) の包だけを受け取り、\(P_i,x,d\)、非根モーメント、行の曲率などを最初から計算し直す。接尾部の (5),(6) には停留や行の符号の仮定はない。初期上限 \(H_i\le 80\) は \(H_i\le A/r<66\) から十分である。\(D,D',D''\) は [TAIL.md](TAIL.md) §3 の等式を \(t\in[0,1]\) の等分区画で伝播させる。各評価先で交差し得る全区画を含め、\(R(as)\) の下端もその都度検査する。必要な交差が空なら成功にはしない。

[二階変分](VARIATION.md) (6) を用い \(z=(\rho,\epsilon,w_1,\ldots,w_m)\) の対称行列を作る。 \(\eta_i\) は \(\rho+\sum_{j\le i} w_j\) と \(\epsilon-\sum_{j>i}w_j\) の任意のアフィン結合。実装では後者の係数に二進近似の \(i/m\) を使う。制約 \(\epsilon=\rho+\sum_i w_i\) の下で両式は同じである。 \(\theta\) は \(z\) の各列ごとに \(R_\theta(0),D_\theta(t)\) の区間を持ち、同次伝播と (2) の源で更新する。応答計算では \(D_\theta\) を区間中点の定数関数と絶対値が半径以下の関数に分ける。最後の \(\int_0^1(1-t)D_\theta(t)\,dt\) は各等分区画の重みを正確に入れて囲う。

### 行列の証明

[spd.hpp](spd.hpp) で対称行列の各成分を \(M_{ij}\pm R_{ij}\) に囲う。任意の正の重み \(w^*>0\) と \(s\ge1\) に対し
\[
 z^\top H z\ge z^\top Bz,\qquad
 B=M-s\,\mathrm{diag}\left(\frac{(R w^*)_i}{w_i^*}\right)
\]
が全実現行列 \(H\) について成り立つ。各誤差に \(2|z_i z_j|\le (w_j^*/w_i^*)z_i^2+(w_i^*/w_j^*)z_j^2\) を使えばよい。重みは中央行列の制約部分空間上の逆からの提案であり、正の有限値だけを必要とする。実装では \(B\) の対角をさらに下端に丸める。

\(T(\rho,w)=(\rho,\rho+\sum w_i,w)\) とし、\(\Delta=10^{-6}\) の二進値を使う。通常精度で \(T^\top BT-\Delta I\) の近似コレスキー因子 \(L\) を作り、区間で残差を計算し直す。
\[
 \|T^\top BT-\Delta I-LL^\top\|_\infty <\Delta/10
\]
を全行で満たせば正定値である。対称行列の絶対値行和が固有値の絶対値を抑え、\(LL^\top\) は半正定値だからである。ログの factor は成功した \(s\)、err は残差の最大絶対行和の上界を表す。近似因子の精度、正確な固有値計算、近似停留点の存在証明は要しない。
