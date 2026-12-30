# 段の順序を既存の極展開なしに証明する

[MODEL](MODEL.md) の (1) と [ACTION](ACTION.md) の (16) を使う。順序の結論は既存の K10_UNIFORM_ORDER と同じ。ここで使う導関数の検査は別のもので、有限・無限両方の検証の入力を減らす。後半の交換計算は [GENERAL_ADJACENT](../bellam-three-cost-welfare/continuous/general-adjacent/GENERAL_ADJACENT.md) の割線比較を、(2) の正測度で直接積分する。

## 1. 全接頭列を一括して押さえる

段の前で $R(t)=(q+t)U'(t)-U(t)$、$P(t)=-U''(t)$ とする。この文脈の $P(t)$ は生存積 $P_i$ と区別する。$R' =-(q+t)P$, $N'=R/(q+t)^2$。$s=1-t, v=as, u=q+v, y=t+v$ とすると (1) から
$$
\begin{aligned}
 R^+(0)&=(1-a)R(a)+\kappa az,\\
 P^+(t)&=(1-a)^2P(y)+2a^2 z R(v)/u^3+a^3 t P(v)/u,\\
 (P^+)'(t)&=(1-a)^3P'(y)+6a^3 zR(v)/u^4
                 +3a^3 zP(v)/u^2-a^4 tP'(v)/u .
\end{aligned} \tag{17}
$$
接頭列の長さをハザード和 $p$ で測り、$0\le t\le T(p)=1-e^{-1.15(.64-p)}$ に限る。$-\log(1-a)\le1.15a$ は $0\le a\le.23$ で成立するので、1 段戻った両引数 $v,y$ はその接頭列の区間に入る。以下、最小点での $\kappa=K$ を使う。

**主張**　この全域で $R>0, P\ge0, P'\ge0, N'>0, N''<0, N'''>0$。さらに $R(0)\le\kappa q$。

cone.cpp は $R,P,P'$ を $d$ で割って検算する。$D=d/\kappa$ とし、$r$ の各帯 $[r_l,r_h]$ で $.022<D\le r_h$ を使う。$p$ を幅 $.001$ の 640 区間に分ける。区間 $j$ の上界 $f_j\ge P/d, g_j\ge |P'|/d$ を次のように構成する。

1. $p$ が区間 $i$ のとき $R(0)/d$ の上界 $b_i$ には
   $$
     1+\frac{p^2+2rp+\min(p^2,.23p)}{2\cdot.022}
   $$
   を使う。(17) で生存係数を 1 に上げ、$R(a)\le R(0)$、$\sum a z=(q^2-r^2+\sum a^2)/2$ を使った。
2. 段の前後が区間 $i,j$、後の $t$ の上界が $T$ のとき
   $$
   c=2-a-a^2 T/u,\quad b=3-3a-a^3 T/u,\quad
   L=2a z b_i/u^3,\quad L'=6a^2 z b_i/u^4+3a^2 z f_i/u^2 .
   $$
   $1-ac,1-ab$ は非負で、それぞれ (17) の $P,P'$ への係数の和の絶対値の上界である。$i=j$ も含めて $c,b>0$ を確認する。同一区間内の任意個の更新は $f_j\ge L/c$, $g_j\ge L'/b$ で押さえられる。$i<j$ の各遷移には $f_i+a(L-c f_i)_+$、$g_i+a(L'-b g_i)_+$ も候補として最大を取る。$f_j$ の確定後に $g_j$ を計算する。$a\le.23$ なので $i<j-231$ は調べる必要がない。
3. $p$ が区間 $j$ にあるとし、$F=\max_{i\le j} f_i$ とおく。$R(0)/d$ の下界は
   $$
     B_0=e^{-p}+\frac{p+(1-r_l)(e^{-p}-1)}{r_h}
             -\frac{p^2+2rp}2 F .
   $$
   (12) の $d_c$ を $d$ に替え、(17) の $R(a)$ による損失を $F\int_0^a(q+v)dv$ で抑えたもの。分子は $p$ で増加する。検査は $q=r+p$ として
   $$
    B_0-(qT+T^2/2)f_j>0,\qquad
    (q+T)^3 g_j < 6 B_0 . \tag{18}
   $$
   である。コードで実際に計算する値はこの 2 不等式の区間評価である。

この検査を段数についての帰納に組み込む。空列では $R=d,P=0$。短い接頭列の主張から (17) が $P\ge0$ と上界を与え、(18) が $R>0$ を与える。ゆえに $N'>0,N''=-2R/(q+t)^3-P/(q+t)<0$。また (1) の展開
$$
 U_i(t)=-d+\sum_{j\le i}(a_j-w_j)N_{j-1}(w_j),\quad
 w_j=(1-t)b_j^*,\quad b_j^*=a_j P_i/P_j
$$
から $P_i'(t)$ は
$\sum_{j\le i}(b_j^*)^3[-3N_{j-1}''(w_j)+(a_j-w_j)N_{j-1}'''(w_j)]\ge0$。
従って $X=q+t$ として
$$
 X^4N'''=6R(t)+3 X^2P(t)-X^3P'(t)
 \ge6R(0)+3q^2 P(t)-X^3P'(t)>0
$$
が (18) から従う。これで同じ段の $N'''$ を先取りしていない。$R(0)\le\kappa q$ は初期条件 $d\le\kappa r$ と (17) から従う。実際 $(1-a)q+az=q+a^2\le z$。

## 2. 隣り合う 2 段の交換

前の接頭列を $q,U,N$ とし、隣り合う 2 段を $a>b>0$ とする。$q\ge r>ab$ は (16) から従う。$c=a+b-ab\le T(q-r)$ なので上の主張は $N$ の $[0,c]$ 全体で使える。$[N]_{l,h}$ は区間の割線勾配とする。
$$
 \mathcal F=[N]_{0,b}-[N]_{0,a}
 =(a-b)\int_0^1\int_0^1 \xi\, k(\xi[b+\theta(a-b)])\,d\xi\,d\theta>0,\quad k=-N''.
$$
入力 $w\in[0,1]$、$s=1-w$。2 段後の $U$ の旧順序から交換後を引いた差を $D(w)$ とする。
$$
 y_a=a(1-b)s,\quad x_a=a-a b s,\quad J_a=a+(1-a)bs,\quad
 C_a=ab^2ws/(q+a+bs),\quad A_a=[N]_{x_a,J_a}
$$
と置き、$b$ 添字は交換する。退化した割線は微分で解釈する。(1) を二度使うと
$$
 D(w)=ab\left\{s[N(y_a)-N(y_b)]+w([N]_{y_b,J_a}-[N]_{y_a,J_b})\right\}
       + C_a(\kappa-bs A_a)-C_b(\kappa-as A_b).
 \tag{19}
$$
特に $D(1)=-ab\mathcal F$。

**第 1 項**　$s[N(y_a)-N(y_b)]\le q\mathcal F/((1-a)(1-b))$。実際 $N'(x)=R(x)/(q+x)^2$ で $R$ が非負減少だから、線形性により $R=1_{[0,l]}$ を調べればよい。$l\ge b$ のとき $\mathcal F(l)\ge\mathcal F(a)=(a-b)/(q(q+a)(q+b))$。一方 $(q+y_a)(q+y_b)\ge s^2(1-a)(1-b)(q+a)(q+b)$ から十分である。$l\le b$ では $\mathcal F(l)=(a-b)l/(abq(q+l))$。分母を $N(y_a)-N(y_b)$ とした比は、分母が正の範囲で $l=\min(b,y_a)$ で最小。$l=b$ は既に示した。$l=y_a$ なら比は $(1-b)(q+y_b)/(bq)\ge s(1-a)(1-b)/q$。

**第 2 項**　$[N]_{y_b,J_a}-[N]_{y_a,J_b}$ は、引数 $y_b+la$ と $y_a+lb$ での $N'$ の差を $0\le l\le1$ で積分したもの。$l\ge s$ では非正。残りを $l=s(1-\xi)$ と置き換える。二つの引数の間の補間点は $(1-a)s[b+\theta(a-b)]$ 以上なので、$k$ の減少性と $\int_0^1\xi k(c_1\xi x) d\xi\le c_1^{-2}\int_0^1\xi k(\xi x)d\xi$ から割線差は $\mathcal F/(1-a)^2$ 以下。$s=0$ は直接従う。

**交差項**　$A_b\le R(0)/((q+x_b)(q+J_b))\le\kappa/(q+J_b)$ で、$q\ge ab$ から $(a+b)s A_b\le\kappa$。$C_b\ge(a/b)C_a$ より、(19) の最終 2 項は $C_a b s(A_b-A_a)$ 以下。割線 $A_b,A_a$ の引数を $x_b+las$ と $x_a+lbs$ で比較する。差は $(a-b)(1-ls)$、補間点は $(1-as)[b+\theta(a-b)]$ 以上である。従って
$$
 A_b-A_a\le(a-b)(1-s/2)\int_0^1 k((1-as)[b+\theta(a-b)])d\theta
 \le\frac{2-s}{(1-as)^2}\mathcal F.
$$
$bs/(q+a+bs)\le1/2$, $s(2-s)\le1$ を合わせる。

以上で
$$
 D(w)\le\frac{ab\mathcal F}{(1-a)^2}(q+w+bw/2)
       \le\frac{ab\mathcal F}{(1-a)^2}(q+a+b+w).
$$
$z=q+a+b$、2 段直後の測度を $\mu$ とすれば $\mu^n(z+w)=Q-z$。根の項を別に積分して
$$
 \mu D\le-ab\mathcal F\left(1-\frac{Q-z}{(1-a)^2}\right)<0 .
$$
最後は $Q-z\le .64-a-b<(1-a)^2$ による。交換は $C,Q,d$ を変えないため、これは交換後に $T_\kappa$ が小さくなるということである。

同値の 2 段にも、$a+\epsilon,a-\epsilon$ とその交換を比較して同じ結論を得る。厳密には接頭列の $N$ も $d$ の変化を通じて変わる。$d$ は比較する 2 列で等しく元の値との差は $O(\epsilon^2)$。差商の極限は元の $d$ を固定して計算できる。$[0,c]$ 上の $N'>0,N''<0,N'''>0$ と $q>a^2$ には余裕があり、$R(0)\le\kappa q$ は $d<\kappa r$ から厳密。従って小さい摂動に対しても上の比較ができ、$\mathcal F/(2\epsilon)$ は厳密に正の極限を持つ。等しい 2 段での停留性に矛盾する。

結論として、全最小点で $a_1<\cdots<a_m$。質量 $f_i$ も正順位では厳密に増加する。
