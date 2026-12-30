# 連続部分と最後の2段を同時に動かす検査

[式 (M1)](MOMENTS.md) で末尾の幅が \(a\le b\) の2個とする。0を許す。\(r,S,a,b\) の速度は独立に取れる。直線にする変数は \(\log(1+r),B,-\log(1-a),-\log(1-b)\) である。\(S=r+B\)。
\[
     \widehat T''>0,\qquad (T-\tfrac14\widehat T)''>0                     \tag{W13}
\]
を全ての非零方向で証明する。\(B=0\) でもその速度を0に固定しない。後ろの段が1個のときは \(a=0,\dot a=0\) として使える。

## 1　二つの関数の表示

\[
 R=S+a,\quad D=a+b,\quad Q=S+D,\quad C=\frac{(1+r)e^{S-r}}{(1-a)(1-b)},
 \quad d=C-1-Q,\quad
 h=\frac aS+\frac bR,\quad Y=\frac{ab}R,\quad Z=h-Y.
\]
この補論の \(h\) は末尾だけの根以外の質量である。2段が隣接するので、2回とも枝を取った道の重みは0。1回の道にはこの2段の左側での引数が0と \(a\) のものがあり、引数の一次モーメントが \(Y\) となる。
[連続解](../fine/FORMULAS.md) の最終座標に \(S\) を使い
\[
 E=e^{r-S},\quad l=\log(S/r),\quad
 P=\int_r^S e^{r-x}dx/x,\quad W=\int_r^S e^{x-S}dx/x,\quad
 M_2=\int_{r<t<u<S}\frac{1-e^{t-u}}{tu}\,dt\,du .
\]
両者を \(F=1+Q+dM-KG\) と書くと
\[
 \begin{aligned}
 M&=(1+Q)P+E(1+h),&
 G&=(r-1)M+(1-S)(1+h)+(1+Q)l+D,\\
 \widehat M&=1+l+M_2+DW+[1+l-(1+S)W]h,&
 \widehat G&=2B-(1+r)l+P+D(2-E)+[B-(1+S)(1-E)]h .
 \end{aligned}                                                        \tag{W14}
\]
実際、連続部分の終端の行を \(u+p t\) とすると、終端の値 \(u+p\) に \(u h+pY+KD\) が加わる。打切りでは \(u h+pY\) を \((u_1-d)h+p_1Y\) に替える。ここで
\[
 \begin{array}{ll}
 p=K l-(d+K(1-r))P,& U=Sp-u=K(S-1)+(d+K(1-r))E,\\
 p_1=K(1-E)-d W,& u_1=K B-dl-p_1,\quad\widehat U=d+Sp_1-u_1.
 \end{array}
\]
この \(p\) は \(p'=K-U/S,\ p(r)=0\) からも求まる。 \(Y=D-Sh\) を使い (W14) を得る。

## 2　行列の計算

\(i,j\) は \(a,b\) のいずれかとし \(t_i=1/(1-i)\) と略記する。微分は \(r,S,a,b\) を独立とする。\(G_r=rM_r\) は (W14) の両方に成立する。\(J=(1+Y)/S+h_S,\ T_i=h_i\) と定める。この式の下添字は偏微分を意味する。
\[
 \begin{gathered}
 h_S=-a/S^2-b/R^2,\quad T_a=1/S-b/R^2,\quad T_b=1/R,\\
 h_{aa}=2b/R^3,\quad h_{ab}=-1/R^2,\quad h_{bb}=0,\quad
 T_{a,S}=2b/R^3-1/S^2,\quad T_{b,S}=-1/R^2,\\
 J_S=-(1+Y)/S^2-Y/(SR)+2a/S^3+2b/R^3 .
 \end{gathered}
\]
\(N=1+l-(1+S)W,\ f=1-(1+S)E\)。\(P_r=P-1/r,\ P_S=E/S,\ W_r=-E/r,\ W_S=1/S-W\) より
\[
 \begin{array}{ll}
 M_r=M-(1+Q)/r,&\widehat M_r=-(1+l-P+Y+(1-E)Z)/r,\\
 M_{rr}=M_r+(1+Q)/r^2,&\widehat M_{rr}=(P+EZ-\widehat M_r)/r,\\
 M_S=P+EJ,&\widehat M_S=NJ+W-Y(l-W)/S,\\
 M_{rS}=M_S-1/r,&\widehat M_{rS}=-(fJ+E-(1-E)Y/S)/r,\\
 M_i=P+E T_i,&\widehat M_i=W+N T_i,\\
 M_{ri}=M_i-1/r,&\widehat M_{ri}=-(f T_i+E)/r.
 \end{array}                                                          \tag{W15}
\]
\(X_j=d M_j-KG_j\) とする。次の式だけは \(X\) をさらに微分するときに \(d\) を固定し、上添字0を付す。
\[
 \begin{aligned}
 X_S&=U J-p-K-VY,&
 X_i&=U T_i-p-K,\\
 X^0_{SS}&=U'J+U J_S-p'-V'Y+VY/R,&
 X^0_{Si}&=U'T_i+U T_{i,S}-p',\qquad X^0_{ij}=U h_{ij}.
 \end{aligned}
\]
真の場合は \(V=K,\ V'=0,\ U'=KS-U,\ p'=K-U/S\)。打切りでは
\[
 U\gets\widehat U,\quad p\gets p_1,\quad V\gets K-u_1/S,\qquad
 U'\gets KS-d-S p_1,\quad p'\gets K-d/S-p_1,\quad V'\gets(u_1-S p_1)/S^2 .
\]
例えば打切りの \(X_i\) は \(d(W+NT_i)-K(2-E+[B-(1+S)(1-E)]T_i)\) の整理から得られる。

以下で \(F\) は \(\widehat T\) または \(T-\beta\widehat T\)。後者では \(M,X,p,U\) とそれらの微分を同じ線形結合に替え、\(\sigma=1-\beta\) とする。前者では \(\sigma=1\)。
\[
 g=C/(1+r),\quad d_r=-rg,\quad d_S=C-1,\quad d_i=Ct_i-1,\quad
 F_r=d_r M+(d-Kr)M_r,\quad F_S=\sigma+d_S M+X_S .
\]
\((\dot r,\dot S,\dot a,\dot b)\) に作用する行列は次の通り。
\[
 \begin{aligned}
 A_{rr}&=(r-1)gM+(2d_r-K)M_r+(d-Kr)M_{rr}+(F_r+F_S)/(1+r),\\
 A_{rS}&=d_r(M+M_S)+d_S M_r+(d-Kr)M_{rS},\\
 A_{ri}&=d_r(t_i M+M_i)+d_i M_r+(d-Kr)M_{ri},\\
 A_{SS}&=CM+2d_S M_S+X^0_{SS},\\
 A_{Si}&=Ct_iM+d_i M_S+d_S M_i+X^0_{Si},\\
 A_{ij}&=Ct_it_j M+d_i M_j+d_j M_i+X^0_{ij}
               +{\bf1}_{i=j}\,(M+\sigma(K-1)+p-UT_i)t_i .
 \end{aligned}                                                         \tag{W16}
\]
実際、\(\ddot r=\ddot S=\dot r^2/(1+r)\)、\(\ddot i=-t_i\dot i^2\)。最後の対角補正は \(Ct_i^2M-t_i F_i\) そのものである。

## 3　被覆と算術

[pair.hpp](pair.hpp) は (W14)–(W16) を実装する。[pair.cpp](pair.cpp) は \(r,B,a,b\) の箱に対し \(K\) の両端で正定値を検査する。各箱では次の順に行う。

1. \(a\le b,\ b\le .31,\ A=B+a+b\) の下限、\(L\le1.1,\ L-A\le .074\) による縮小と棄却を行う。\(2(-\log(.75)-.25)>.074\) なので最初から \(a\le1/4\)。\(d-4.36r\) は、他を固定して \(B,a,b\) を大きくすると増加し、\(L\le1.1\) で \(r\) に関して減少する。幅の下端と \(r\) の上端での棄却が有効である。
2. [4変数の一次式](affine.hpp) による包含を使う。これは [定理29の計算](../fine/ARITHMETIC.md) §1,2 の共有変数を三つから四つに増やしたもの。関数の値は中心の \(r,S\) に [同じ級数](../fine/core.hpp) を用い、2階微分による剰余は箱全体で包む。\(B=0\) を含む箱でも級数を使う中心では \(S-r>0\) を検査する。
3. 最初に各成分の区間に対して正のピボットだけで対称消去できるか調べる。失敗したとき、中心の数値行列から対角1の下三角行列 \(L_*\) を提案する。**元の4変数の一次式に戻り**、\(L_* A L_*^\top\) を包含して同じ検査を行う。成功すれば元の行列も正定値である。提案の精度は結論に影響しない。これでも失敗した箱は二分して双方を検査する。

[検査結果](../logs/wide_pair.txt) は115,036節、採択54,234箱。初期の \(r\) の区間は6個。端点と幅の方向を含む正定値であり、(M1) のコンパクト性により下限は一様に正である。

[sample.py](sample.py) は §1 の \(u+p\) と末尾項の式を、(W16) を使わず2次まで展開する。指数、対数、積分については有理数の模擬値を与え、それらの微分には端点の恒等式を使う。実際に証明で使う [行列計算を呼び出して](sample.cpp) 全成分と照合した。真の木、打切り、差の [計192行列、1,920成分](../logs/wide_sample.txt) で、この別計算で得た有理数が全て包含された。積分そのものの精度はこのテストの対象外であり、上記の級数と余りの証明による。
