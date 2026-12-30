# 任意の売り手から非増加な利潤への比較

[定理55](GENERAL.md) の (C50) の設定で、実際の価値を \(V_F\) と書く。\(E_F(V_F)=1,\ F(V_F-)=1,\ 0<d_F<1,\ V_F\le1+K d_F\)。\(K=K_*\) でよい。左辺を
\[
              R_F=-d_F+\int_{d_F}^1 L(p_F(y),V_F)s_F'(y)\,dy
\]
とする。\(p_F\) は利得座標の逆関数、\(f_F(y)=F(p_F(y))\)、\(s_F\) は [式 (C47)](GENERAL.md) で閾値を \(d_F\) とした関数である。

## 1　最高利潤に届く価格

\(Q_F(y)=(V_F-p_F(y))f_F(y)\) とする。\(Q_F(y)+y\) は \(c\le p_F(y)\) の利得 \((V_F-c)dF(c)\) の和であり非減少。\(Q_F\) は右連続で上半連続、正の内部で正であり、\(Q_F(1)=0\) である。
\[
 Z_*(y)=\max_{y\le u\le1} Q_F(u),\qquad
 b(y)=\min\{u\ge y: Q_F(u)=Z_*(y)\}.
\]
\(Z_*\) は非増加の1リプシッツ関数である。実際、\(y<y'\) で \(b(y)<y'\) なら \(Q_F(y')\ge Q_F(b(y))-(y'-b(y))\)、そうでなければ最大値は変わらない。利潤が等しいなら低い価格が選ばれるので、\(0<y<1\) では
\[
                   L(p_F(y),V_F)=1-b(y)-Z_*(y).
\]
接触集合 \(\{Q_F=Z_*\}\) は閉じており、\([d_F,1]\) における最初の点を \(h=b(d_F)<1\) とする。
\[
 \begin{gathered}
 T=h+Q_F(h),\quad t=1-T,\qquad
 Z(y)=\begin{cases}T-y& y<h,\\ Z_*(y)&y\ge h,\end{cases}\quad
 g=1+Z',\\
 J(y)=1-y-Z(y)=\int_y^1g(x)dx .
 \end{gathered}                                                           \tag{C51}
\]
\(Z\ge Q_F\) は \(y<h\) では利得和の単調性から従う。\(g\in[0,1]\) は \(h\) まで0。\(t=0\) なら \(R_F=-d_F\) なので \(t>0\) とする。

\(y\in[d_F,h)\) で実際の損失は \(t=J(y)\)。\(y>h\) で \(Q_F=Z\) なら損失は \(J(y)\)。残りの集合は高々可算個の開区間 \((\alpha,\beta)\) の和である。各区間で \(Z\) は定数 \(q=Q_F(\alpha)=Q_F(\beta)>0\) となり、選ばれるのは \(b(y)=\beta\)。従って
\[
         R_F=-d_F+\int_{d_F}^1 J(y)s_F'(y)dy
                    -\sum_{(\alpha,\beta)}\int_\alpha^\beta(\beta-y)s_F'(y)dy.
                                                                             \tag{C52}
\]
\(Z\) の最大値だけで評価すると最後の減少を取り落とす。

## 2　比較分布と二つの費用差

\(Q_F\) について
\[
   \int_0^1 (1/Q_F(y)-1/(1-y))dy=\log(V_F-p_F(0))
\]
である。実際、\(Q_F(y)\le1-y\)、正の内部では \(p_F'=1/f_F\) を使える。端では \(p_F(0)\) への連続性と \((1-y)/(V_F-p_F(y))\to1\) を使う。従って \(Q=Z\) は [定理54 (C31)–(C32)](PROOF.md) の条件を満たす。そこで得られる売り手を \(G\)、その価値・累積・感度を \(V,f,H(y)\)、同じ文書 §4 の関数を \(B(y)\) とする。以下、定数 \(H=H(h)\) を用いる。\(H(y)=H\) は \(0<y\le h\) で成立する。\(f(h)=T/V\)。

元の低い費用を保つため、\(l(y)=f_F(y)/f_F(h)\) を \(0<y\le h\) で用い
\[
 M=\int_0^h (1/l(y)-1)dy\ge0,\qquad
 \eta=\int_h^1 (1/Q_F(y)-1/Z(y))dy\ge0
\]
とする。前者は有限で、\(h+M=f_F(h)(p_F(h)-p_F(0))\) である。さらに
\[
 \eta=\log\frac{V_F-p_F(h)}{V-p(h)}=\log\frac{f(h)}{f_F(h)},\qquad
              V_F=p_F(0)+V(1+M/T)e^\eta .                                  \tag{C53}
\]
最初の等号は上の差の積分を \(h\) から使ったものである。比較の中間に、低い部分だけ元のままにした売り手を挟む。その累積を利得座標で
\[
             \widetilde f(y)=
              \begin{cases} f(h)l(y)&y\le h,\\ f(y)&y>h \end{cases}
\]
とし、価格を \(\widetilde p(x)=\int_0^x 1/\widetilde f(y)\,dy\)、価値を \(\widetilde V=\widetilde p(1)\) とする。非減少の右連続な累積で、この積分は有限だから売り手が定まる。右端1における利潤0を基準に戻すと \(\widetilde Q=Q_F\) は \(y\le h\) で成り立ち、\(y\ge h\) では \(\widetilde Q=Z\)。以下 \(s_F,\widetilde s,s_G\) の三つの得点は全て同じ \(d_F\) で比較する。

ここで二つの係数の余裕を示す。
\[
           T>1/2,\qquad \mu_0=t/T<1,\qquad VH/K>t .                         \tag{C54}
\]
実際、\(g\) を \([d_F,d_F+t]\) に詰めると \(Z\) は最大になるので
\[
          1+K d_F\ge V\ge T\exp(t/(T-d_F)),\qquad d_F<T .
\]
右辺は \(T\) が小さいほど大きい。\(T\le1/2\) なら
\[
          V\ge\tfrac12 e^{1/(1-2d_F)}
            \ge\tfrac43(1+2d_F+6d_F^2)>1+(101/25)d_F ,
\]
と矛盾する。最後に \(H\ge1/T\) は [積分比較](SINGULAR.md) §1 による。\(T\ge3/5\) なら \(KTt\le(101/25)(6/25)<1\le V\)、それ未満なら \(\log V\ge t^2/2>2/25\) により \(V>KTt\) である。

## 3　子の得点に生じる増分

\(y<x\) のときに低い価値 \(p_F(x)\) で留保 \(p_F(y)\) をそのまま入札する利潤を
\[
 Q_{F,x}(y)=f_F(y)\int_y^x\frac{du}{f_F(u)}
           =Q_F(y)\left(1-e^{-\int_y^x du/Q_F(u)}\right)
\]
と書く。類似の記号を他の二分布にも用いる。(C48) を積分順を替えて書けば、\(x\ge d_F\) で
\[
     x s_F(x)=x-d_F+\int_{d_F}^x (x-y-Q_{F,x}(y))s_F'(y)dy .
\]
ここでは実際の入札を使っていない。留保入札での利得は \(y+Q_{F,x}(y)\) であり、積分はこの入札による逸失利得の平均である。

\(v=s_F-\widetilde s\) とおく。\(h\) までは累積の比が同じなので \(v=0\)。\(x\ge h\) で二つの式の差を取ると
\[
 \begin{split}
 x v(x)-\int_h^x v(y)(p(x)-p(y))df(y)
      =\int_{d_F}^x \big(\widetilde Q_x(y)-Q_{F,x}(y)\big)s_F'(y)dy .
 \end{split}
\]
左の積分を \(G\) で書けるのは、\(h\) から先で \(\widetilde f=f\) となり価格差も同じだからである。ここで
\[
          \nu(dx)=g(x)B(x)\,dx/Z(x)=-dH(x)
\]
を両辺に掛けて積分する。(C40) は \(g\) が指示関数でなくても同じ積分順の交換と \(df=g f\,dx/Z\) により成立する。従って左辺の積分は \(\int_h^1 g v\) に等しい。具体的には
\[
   \int_y^1 Q_x(y)\nu(dx)=yB(y)-Z(y),\qquad
   \left(V-p(y)+\int_y^1(p(x)-p(y))\nu(dx)\right)df(y)=y\nu(dy).
\]
測度 \(\nu\) の全量は \(H-1<\infty\)。全ての式は \(h>0\) で有界な積分として扱える。

\(Q_F\le\widetilde Q\) なので、右辺の差は \(Q_F(y)=\widetilde Q(y)\) の点で非正。区間 \((\alpha,\beta)\) 内で \(\Delta(y)=q-Q_F(y)>0\) と書けば、差は \((\Delta(y)/q)Q_x(y)\) 以下である。さらに
\[
    0\le yB(y)-q\le q\left(\frac1{y+q}-1\right)\le q\mu_0
\]
は \(B(y)\le q/[y(y+q)]\) と \(y+q\ge T\) から従う。これで
\[
                   \int_h^1 g v\le
                \mu_0\sum_{(\alpha,\beta)}\int_\alpha^\beta
                          \Delta(y)s_F'(y)dy                                \tag{C55}
\]
となる。

## 4　飛び越えた区間ごとの相殺

\((\alpha,\beta)\) の中で
\[
 C(y)=y-\alpha-\Delta(y)
     =\int_{p_F(\alpha)<c\le p_F(y)}(V_F-c)dF(c)\ge0 .
\]
従って \(1-f_F(\alpha)/f_F(y)\le C(y)/Q_F(y)\)。\(u_F(y)=\int_{d_F}^y f_F(x)/f_F(y)\,dx\)、\(D_\alpha=\alpha-u_F(\alpha)\ge d_F\) と書くと
\[
   D_\alpha\le y-u_F(y)\le D_\alpha+yC(y)/Q_F(y).
\]
実際、左は \(f_F\) が非減少だからであり、右は \([d_F,\alpha]\) の分母の変化と \([\alpha,y]\) の増分をともに \(1-f_F(\alpha)/f_F(y)\) で抑えたもの。

(C55) で \(s_F'(y)=(y-u_F(y))/y^2\) を使う。\(C(y)\le y,\ \Delta(y)\le y-\alpha\) であるから、一区間での上限は
\[
     \mu_0 D_\alpha\int_\alpha^\beta\frac{y-\alpha}{y^2}dy
         +\mu_0 q\int_\alpha^\beta(1/Q_F-1/Z)\,dy .
\]
最初の積分は \(\int_\alpha^\beta(\beta-y)/y^2\,dy\) 以下である。中点で折り返せばよい。従って最初の項は \(\mu_0<1\) により (C52) の最後の減少の中に収まる。二つ目では \(q\le T\) なので \(\mu_0 q\le t\)。\(J=\int_y^1g\) に注意すると (C52),(C55) から
\[
                 R_F\le -d_F+\int_h^1 g(x)\widetilde s(x)dx+t\eta .           \tag{C56}
\]
ここでは区間内に費用の原子が一つか複数か、連続部分があるかを区別する必要がない。

## 5　最初の接触より低い部分

\(H=H(h)\) は \(h\) まで一定である。\(\Delta_s=\widetilde s(h)-s_G(h),\ D_1=\int_{d_F}^h(1-l(y))dy\) とすると、\(x\ge h\) で
\[
 \widetilde s(x)-s_G(x)
      =\Delta_s+D_1 f(h)\int_h^x \frac{dy}{y^2 f(y)},\qquad
 \int_h^1 g(\widetilde s-s_G)=t\Delta_s+(t/h+1-H)D_1 .
\]
後の係数は \(f(h)\int_h^1 J(y)/(y^2 f(y))dy=B(h)-Z(h)/h\) であり非負。ここで \(J=1-y-Z\) と \(-((V-p(y))/y)'=1/(y f(y))+(V-p(y))/y^2\) を使った。

\(w(y)=1/l(y)-1\) は非負・非増加であり積分は \(M\)。\(x<y\le h\) に対し
\[
        1-l(x)/l(y)=\frac{w(x)-w(y)}{1+w(x)}\le w(x)-w(y).
\]
従って \(D_1\le\int_{d_F}^h w(y)dy\) である。また \(\Delta_s\) では
\[
 \int_{d_F}^h\int_{d_F}^y(1-l(x)/l(y))\,dx\,\frac{dy}{y^2}
                 \le\int_{d_F}^h (d_F/y^2-1/h)w(y)dy.
\]
右辺は順を替えた結果で、被積分関数の符号は仮定していない。合わせて
\[
 \int_h^1 g(\widetilde s-s_G)
 \le\int_{d_F}^h (t d_F/y^2+1-H)w(y)dy
 \le M\,\max_{d_F\le z\le h}(1-d_F/z)(t/z+1-H).
\]
最後は \(w\) の上側レベル集合が左端0からの区間であることから、その各々で積分を長さで割った上限を用いた。\(d_F\) 未満で終わるレベル集合の寄与は0。最大点を \(z\) として固定する。

## 6　得られた上限と等号

\(d=(V(1+M/T)-1)/K\le d_F\) とする。(C53) より \(d_F-d\ge V\eta/K\)。また (C34) により
\[
 -d_F+\int_h^1 g s_G = \int_h^1 x\,g B/Z\,dx-d_F H.
\]
ここで \(s_G\) は閾値 \(d_F\) である。従って (C54),(C56) より
\[
 \boxed{\quad R_F\le\mathcal R(g,z,M):=
           \int_z^1\frac{xg(x)B(x)}{Z(x)}dx
              -d H+M(1-d/z)(t/z+1-H) .\quad}                                \tag{C57}
\]
\(g\) は \([0,z]\) でほとんど至る所0、\(d\le z,\ H=H(z)\)。\(\eta>0\) なら \(VH/K>t\) によって真の不等式である。\(V_F<1+Kd_F\) または \(p_F(0)>0\) でも真である。

[拡張した最大化](AUGMENTED.md) により、(C57) の右辺は \(1/K\) 以下で、等号なら \(M=0\) かつ \(G\) が (C38) の最小点の分布である。左辺でも等号なら \(\eta=M=0\)。\(h\) まで \(l=1\) がほとんど至る所成り立ち、\(h\) からは \(Q_F=Z\) がほとんど至る所成り立つ。\(f_F(h)=f(h)\) と \(p_F(0)=0\) に注意すると、価格、分布関数は一致する。実際 \(y\le h\) では累積の右連続性を使い、その上では \((\log(V_F-p_F(y)))'=-1/Q_F(y)\) を積分すればよい。これで (C50) の等号も元の任意の売り手に戻る。

