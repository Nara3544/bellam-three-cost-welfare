# 連続極限で費用を動かしたときの一次係数

[一様な安定性の証明](PROOF.md) に使う。ここでの計算に必要な連続側の入力は、二変数族での停留性と [小さい有理区間](../logs/limit.txt) だけである。任意の分布からの極限の同定とは分けておく。

## 1　記号と微分方程式

[定理20](../law/PROOF.md) の連続側の最適値で
\[
 Q=r+A,\quad C=(1+r)e^A,\quad d=C-1-Q,\quad
 \alpha_*=1/C,\quad f_*=e^{-A},\quad K=K_\infty,\quad
 \phi(q)=1-\frac{e^{r-q}}{1+r},\quad s=\phi(r),\quad T=\phi(Q).
\]
高い価値を1とする。売り手の費用は確率 \(f_*\) で0、残りは累積確率 \(p\in(f_*,1]\) において \(c=1-\alpha_*/p=\phi(Q+\log p)\)。従って \(dp=p\,dq\)。正費用を \(c=\phi(q)\) と書くと \(E(c)=\alpha_*q\)、平均費用は \(\alpha_*d\) である。高い価値の重みを1とした買い手の低い部分は
\[
 B(q)\,dq,\qquad
 M(q)=1+\int_q^Q B(y)\,dy,\quad
 J(q)=1+Q-q M(q),\qquad B(q)=J(q)/q,\qquad H=M(r)-1.
\]
そこで \(M'=-J/q,\ J'=J-M\)、終端で \(M=J=1\)。\(M-J\) は微分すると \(M-J-J/q\) である。終端から逆に解けば \(M\ge J\ge1\) である。例えば \(J>0\) の区間で \(M-J=e^q\int_q^Q e^{-y}J(y)dy/y\ge0\) となるので、この区間が全体に延びる。特に
\[
 \mathcal J(c):=1-c+\int_q^Q(\phi(y)-c) B(y)\,dy=(1-c)J(q).
 \tag{W1}
\]
両辺は \(c=T\) で一致し、\(c\) 微分が \(-M(q)\) である。

留保の累積分布を \(1+K\) 倍した関数を \(n\) と書く。ここで必要な部分は [応答の極限](../law/RESPONSE.md) (U4) から
\[
 \ell=\frac{\alpha_*d}{Kf_*},\qquad
 n(c)=\max(0,K-\alpha_*d/(f_*c))\quad(0<c\le s),\qquad
 n(\phi(q))=K+u(q)/q ,
\]
\(n(c)=0\) を \(c\le0\) でも用いる。\(u'=w,\ w'=K+u/q-w,\ u(r)=-d,\ w(r)=0\)。以下では \(\mathfrak n(q)=n(\phi(q))\) とおく。
\[
 \begin{aligned}
 R(q)&=qw-u=K(q-1)+(d+K(1-r))e^{r-q},\\
 g(q)&=\mathfrak n'(q)=(1-\phi(q))n'(\phi(q))=R(q)/q^2,\\
 g'&=K/q-(1+2/q)g,\qquad
 1+K-\mathfrak n(Q)=R(Q)/(Q(1+Q)).
 \end{aligned}                                                     \tag{W2}
\]
\(R'=Kq-R,\ R(r)=d\) なので \(g>0\)。最後の等式には \(u(Q)+w(Q)=1+Q\) を使った。関数 \(n\) は \(s\) で左右の傾きが等しい。\(T\) での傾きは以後、左微分を指す。

下記の粗い評価で十分である。
\[
 \begin{gathered}
 .0678<r<.068,\quad .640<Q<.641,\quad 4.037<K<4.039,\quad .252<d<.254,\\
 0<\ell<s,\qquad .28<\mathfrak n(r)<.34,\quad
 4.20<\mathfrak n(Q)<4.30,\quad 0<g(Q)<2.1,\\
 M(r)>3,\quad J(r)<1.5,\quad K+\mathfrak n(r)>\mathfrak n(Q).
 \end{gathered}                                                     \tag{W3}
\]
実際 \(M(r)\ge1+\log(Q/r)>3\) で、\(J(r)=1+Q-rM(r)\)。他は極限の箱を代入すればよい。[有理数だけの検算](profile.py) も付した。

## 2　係数の二つの相殺

\(n\) を \(T\) の右に連続かつリプシッツに延ばし、1で \(1+K\) になるようにする。延長の具体的な選び方は [留保の構成](RESERVE.md) §1 にある。次の関数は売り手の一つの費用を動かしたときの、利潤の比較で後の順位に飛ぶ効果を入れる前の式である。
\[
 \begin{split}
 \mathcal A(c)={}&
 \max(1,c)-(1-c)^+ n(c)\\
 &+\int_r^Q\{c-(K-\mathfrak n(y)+n(c))(\phi(y)-c)^+\}B(y)\,dy .
 \end{split}                                                       \tag{W4}
\]
\(c=\phi(q),\ r<q<Q\) で \(b(q)=\mathcal A'(c)\) と書く。両端では内側の極限を使う。(W1) により
\[
 b(q)=H+K(M(q)-1)+\mathfrak n(q)M(q)
       -\int_q^Q\mathfrak n(y)B(y)\,dy-g(q)J(q).                       \tag{W5}
\]
このとき
\[
 \boxed{\qquad \mathcal A(s)=\mathcal A(0),\qquad
                      \int_r^Q b(q)\,dq=0 .\qquad}                  \tag{W6}
\]

証明のため、いったん \(f,\alpha\) を独立に最適値の近くで動かし、\(r'=f/\alpha-1,\ Q'=r'-\log f,\ C'=1/\alpha,\ d'=C'-1-Q'\) とする。対応する正費用を \(c(q)=1-\alpha e^{Q'-q}\) と書く。上の微分方程式で買い手の重み \(B_{\rm new}\) を作る。留保の関数 \(n\) と \(K\) は元の値に固定する。変えた買い手を使う (W4) の式では、積分内の \(\mathfrak n(y)\) を \(n(c(y))\) とする。

この式を変えた売り手について平均すると \(n\) に掛かる項は全て相殺される。実際、\(n(c(q))\) の係数は \(E(c(q))B_{\rm new}(q)-p\,\mathcal J_{\rm new}(c(q))=0\)。ここで (W1) は変えたパラメータでも成立し、\(p(1-c(q))=\alpha\)。費用0の点で \(n(0)=0\) である。従って平均は
\[
 1+\alpha d'(M_{\rm new}(r')-1)-K\alpha\int_{r'}^{Q'}qB_{\rm new}(q)\,dq
  =\alpha\{1+Q'+d'M_{\rm new}(r')-K\int_{r'}^{Q'}J_{\rm new}(q)\,dq\}.
\]
右辺は [連続の目的関数](../fine/FORMULAS.md) (F3) の \(\alpha T_c\) である。最適点では値と両偏微分が0。

さらに、売り手を変えるとき (W4) を作る買い手だけを元の値に戻しても、平均の差は変位の二乗の大きさである。実際、低い価値における被積分関数の売り手平均は、元の売り手なら \([s,T]\) で (U4) により0であり、その近くでは区間からの距離の定数倍以下である。売り手を動かした影響も変位の定数倍以下である。これは (W4) の各項が費用について共通にリプシッツで、分位点で結合した総移動量が変位の定数倍以下だからである。低い価値の密度は両端が滑らかに動く区間上の滑らかな関数なので、両測度の全変動距離も変位の定数倍以下である。ここで高い価値は常に1に重み1。

従って \(f\mathcal A(0)+\int_f^1\mathcal A(1-\alpha/p)\,dp\) の両偏微分が0である。\(f\) 微分と \(\alpha\) 微分がそれぞれ (W6) を与える。\(T\) における傾きの飛びは積分の端点1点に限られ、支配収束が使える。

## 3　符号を決める

(W5) の微分には大きな相殺がある。
\[
 b'(q)=\frac{2}{q}\{(1+Q)g(q)-KJ(q)\}.                                    \tag{W7}
\]
実際、\(\mathfrak n M\) と積分の和の微分は \(gM\) だけであり、(W2) と \(M+J/q=(1+Q)/q\) を使う。中括弧を \(w_0(q)\) とする。\(q\le.15\) なら \(R(q)\ge d e^{r-q}>.23\) なので \(g(q)>K\) であり、\(w_0>0\)。それ以降の任意の零点では
\[
 w_0'(q)=\frac Kq\{2(1+Q)-(3+2q)J(q)\}<0
\]
である。実際 \(J\ge1,\ 2(1+Q)<3.282\)。よって \(b\) は初め狭義に増加し、その後は減少に高々1回移る。しかも
\(b(Q)=H+\mathfrak n(Q)-g(Q)>0\) である。(W6) より \(b(r)<0\)、零点はちょうど1個であり
\[
 \int_x^Q b(q)\,dq\ge c_0\min(x-r,Q-x)\qquad(r\le x\le Q)                 \tag{W8}
\]
となる絶対定数 \(c_0>0\) がある。実際、内部で正であり、両端の比の極限も正である。さらに (W3)–(W5) より
\[
             b(q)\ge H+\mathfrak n(q)-1.5\,g(q).                           \tag{W9}
\]
後の計算では \(b\) の負の部分を無視せず、この \(1.5\) を上回る別の項を加える。

## 4　空白区間と右側の余分な費用

\(0\le c\le s\) では (W4) から、\(L_0=(1+K)H-\int_r^Q\mathfrak n B>0\) として
\[
 \mathcal A(c)-\mathcal A(0)=
 L_0 c-n(c)\left(1-c+\int_r^Q(\phi(y)-c)B(y)\,dy\right).
\]
\(\ell<c<s\) では右辺の二階微分は正である。括弧は正で傾き \(-M(r)\)、\(n\) は増加凹だからである。\(s\) での傾きが \(b(r)<0\) なので \([\ell,s]\) で狭義減少する。(W6) により
\[
              \mathcal A(c)>\mathcal A(s)=\mathcal A(0)
                    \qquad (0<c<s).                                        \tag{W10}
\]
また \(0<c<\ell\) での傾きは \(L_0\) である。

\(c>T\) では \(n\) の延長を、傾き \(D_+=g(Q)/(1-T)+\sigma\) の直線で \(1+K\) に達したところから水平にしたものとする。十分小さい固定の \(\sigma>0\) を取る。\(T<c<1\) での (W4) の傾きはほとんど至る所で \(H+n(c)-(1-c)n'(c)\) であり、\(b(Q)-(1-T)\sigma>0\) 以上である。\(c>1\) では \(H+1\)。従って
\[
                  \mathcal A(c)-\mathcal A(T)\ge c_1(c-T)
                              \qquad(c>T)                                  \tag{W11}
\]
となる絶対定数 \(c_1>0\) がある。
