# 低い費用の平均を加えた最大化

[定理55](GENERAL.md) の最後の補題。[区間ごとの比較](GAP.md) の上界 (C57) を、\(K=K_*\) で最大化する。数値部分では \(K\le K_0=101/25\) を使う。

## 1　問題

[定理54](PROOF.md) の (C31),(C32) に従う \(g\) とその比較売り手を用いる。同文書での \(Q\) を \(Z\) と書く。\(t=\int_0^1g>0,\ T=1-t,\ V\) を定める。新たに \(M\ge0,\ 0<z\le1\) を選ぶ。
\[
 \begin{gathered}
  d_0=(V-1)/K,\quad c=V/(KT),\qquad
  d=d_0+cM,\qquad d\le z,\qquad
              g=0\ \text{a.e. on }[0,z],\\
 H=H(z),\quad b=t/z+1-H,\quad
 I=\int_z^1 xg(x)B(x)/Z(x)\,dx,\qquad
              \mathcal R= I-d H+M(1-d/z)b .                                \tag{C58}
 \end{gathered}
\]
\(b\ge0\) は [低い部分の計算](GAP.md) §5 の通り \(B(z)-Z(z)/z\) が非負の積分だからである。\(H\ge1,\ I\le-\log T\) は [積分の比較](SINGULAR.md) §1 による。

**結論。** \(\mathcal R\le1/K\) であり、等号なら \(M=0\) かつ \(g\) は (C38) の最小点を与える一区間の指示関数である。

上限が \(1/K\) 以上なら最大点が存在する。実際 \(cM\le d\le z\) なので
\[
                \mathcal R\le-\log T+M t/z\le-\log T+K t
\]
であり \(t\to0\) は排除できる。さらに \(V\le1+K,\ M\le K,\ \log V\ge\log T+t/T\ge t^2/2\)。従って \(T,z\) は0から離れている。\(Z\) の一様収束と \(z,M,V\) の収束を得る部分列を取る。極限でも \(g=1+Z'\) は \(z\) 以前で0である。[定理54 §4](PROOF.md) と同じく、極限の \(Z\) は内部で正、対応する \(V\) は列の極限以下。\(H(x)\) は \(x>0\) で収束し、引数 \(z\) も動く場合は \(B(z)\) の積分に優収束を使える。さらに
\[
                  I=zH(z)-1+\int_z^1 H(x)dx
\]
から \(I\) も収束する。極限で \(V\) が小さくなると \(d\) も小さくなり、\(\mathcal R\) は下がらない。ゆえに最大点を取れる。

\(M=0\) なら \(\mathcal R=s(1)-1\) で、定理54により結論は従う。以下 \(\mathcal R\ge1/K\) となる最大点で \(M>0\) とする。\(b=0\) または \(d=z\) なら \(M=0\) にすると真に増える。従って \(b>0,\ d<z\) としてよい。\(M\) の二次関数を最大化する一次条件と最大値は
\[
 \begin{gathered}
  (1-d_0/z)b-cH=2cM b/z>0,\qquad
           \tau=cM,\quad U=M b/z,\\
            \mathcal R=I-d_0H+\tau U .                                    \tag{C59}
 \end{gathered}
\]

## 2　\(g\) の一次変分

\(z,M\) は固定し、\((z,1)\) の内部に台を持つ変分を使う。\(d<z\) なので小さい変分で \(d\) の制約が問題にならない。定理54 §5 の式に次の変更を施す。
\[
 \begin{gathered}
 u_*(x)=u(x)-M(1-d/z) f(z)/f(x),\qquad
        u(x)=\int_d^x f(y)/f(x)\,dy\quad (x\ge z),\\
 \Lambda=(1/K+d)(H+U),\qquad
       L=M(1-d/z)/z-VM(H+U)/(K T^2),\\
 \Gamma(x)=L+\frac{u_*(x) B(x)}{Z(x)}
               +\int_0^x\frac{g(y)u_*(y)B(y)-\Lambda}{Z(y)^2}dy
                 \qquad (x\ge z).
 \end{gathered}                                                            \tag{C60}
\]
積分内の \(u_*\) は \(z\) 未満で0とする。

実際 \(\mathcal R=s(1)-1+M(1-d/z)b\) であり、\(s\) の閾値は \(d\)。定理54の \(uB\) に掛ける変分は \(\delta(g/Z)\)。\(H=1/z-B(z)\) の変分は
\(\int_z^1 f(z)B(y)\delta(g/Z)(y)/f(y)\,dy\)
だから \(u_*\) が出る。\(d\) で微分した係数は \(-H-U\)、かつ
\[
                   \delta d=(1/K+d)\delta\log V+VM\,\delta t/(K T^2).
\]
\(b\) の \(t\) による変化も入れれば \(\delta\mathcal R=\int_z^1\Gamma\,\delta g\) となる。

\(u_*'=1-gu_*/Z\)、\(x-u_*\ge d>0\)。\(u_*\) 自身の非負性は必要ない。従って (C36) は \(Q,u\) を \(Z,u_*\) に替えて成立する。すなわち
\[
 Z^2\Gamma'=P-\Lambda,\qquad
 P=(Z+u_*)B-u_*Z/x^2,\qquad
 P'=2g B-2Z(x-u_*)/x^3 .
\]
\(u_*\) は有界なので末尾で \(\Gamma<0\)。\(\Gamma\) が負となる区間では \(g=0\) で \(P\) が狭義に減少するから、\([z,1)\) で \(\{\Gamma\ge0\}\) は一区間である。その左端が \(z\) の場合もある。定理54と同様に、零集合が正測度なら \(P=\Lambda,\ P'=0\) が同時に起こる。

## 3　消える一次変分を再び除く

その点で \(x-u_*\le x^2/(x+Z)\) だから \(Z+u_*>0\)。従って [基本上限 (C43)](SINGULAR.md) をそのまま用いて
\[
         H+U\le \frac{(1-\sqrt d)^2}{1/K+d}\le
                   L_0(d):=\frac{(1-\sqrt d)^2}{k_0+d},\qquad k_0=1/K_0 .
\]
\(0<y<1\) で \(L_0(y)\) は減少かつ凸。分子、分母の逆数がともに正、減少、凸である。\(1\le H\le K_0\) で \(L_0(D_H)=H\) となる解は
\[
         D_H=\left(\frac{1-k_0 H}
                  {1+\sqrt{1+(H-1)(1-k_0 H)}}\right)^2 .
\]
\(d_0\le d\le D_H\) なので、\(L_0\) を両端を結ぶ直線で抑えて
\[
    \tau U\le (d-d_0)(L_0(d)-H)
           \le (D_H-d_0)(L_0(d_0)-H)/4 .
\]
両端が一致すれば寄与0。これを (C59) と \(I\le-\log T\) に使い
\[
       -\log T\ge k_0+d_0H-\tfrac14(D_H-d_0)(L_0(d_0)-H).                  \tag{C61}
\]
ここで \(VH\le K\) も従う。従って \(1\le V,H\le5\) であり、[有理数検査](augmented.py) は [区間比較](SINGULAR.md) §3 と同じ箱を扱う。変更点は以下のみである。

* \([v,w]\times[h,j]\) の箱で \(d_-=(v-1)k_0\)、\(D_h\) の平方根を下から評価した上限 \(D^+\)、\(L_0(d_-)\) の平方根を下から評価した上限 \(L^+\) を使う。\(d_->D^+\) または \(L^+<h\) なら除外する。\(h>K_0\) でも同様。
* 下限 \(\ell_0=k_0+d_-h-(D^+-d_-)(L^+-h)/4\) を使う。これは \(D_H\le D_h\) と \(L_0(d_0)\le L_0(d_-)\) による。\(0<d_0<1\) は真の候補での条件であり、検査する箱も \(d_-\le4/K_0<1\) に収まる。平方根の切捨ては \(10^{-10}\) の格子で行う。
* \(g=0\) は \(z\ge d_0\) まで成立するため、平均と両端を保った比較では \(\alpha\ge d_0\) を使える。これ以後は同じ8等分の下限を使う。

[記録](../logs/control_augmented.txt) は641枚で全て除外できた。従って \(g\) は一区間の指示関数である。

## 4　一区間の最適化から正の \(M\) を除く

区間を \([\alpha,\beta]\) とし、定理54 §6 の \(r=\alpha/q,\ A=(\beta-\alpha)/q,\ q=1-\beta\) に戻る。
\[
 \begin{gathered}
 L=r+A,\quad C=(1+r)e^A,\quad D=C-1-L,\quad H=h(r),\quad J=H-1,\\
 q=1/(1+L),\qquad I=qG_c,\qquad c=e^A/K,\quad t=qA,\\
                 p=D/K,\qquad x=z/q,\qquad p<x\le r.
 \end{gathered}
\]
\(J\) はここでは感度から1を引いたもの。\(b=A/x-J>0\)。\(W=1-Jx/A>0\) とおくと、(C59) より
\[
 B_*=(1-p/x)\sqrt W-\frac{cH x}{A\sqrt W}>0,\qquad
 \tau U=\frac{q A B_*^2}{4c}.
\]
実際 \(\tau U=z[(1-d_0/z)b-cH]^2/(4c b)\) である。従って
\[
           C+D J-K G_c\le K A B_*^2/(4c).                                  \tag{C62}
\]

\(p<r\) から \(e^A-1<K\) なので \(A<2\)。\(B_*\le1\)、\(G_c\le A+A^2/4\) から
\[
 C\le K_0(A+A^2/4)+K_0^2 A/(4e^A),
          \qquad A>1/10,\qquad r<24 .
\]
最後の二つはそれぞれ \(A\le1/10,\ A\le2\) で右辺を上から抑えればよい。

[検査](prefix.py) では \(0\le r\le24,\ 1/10\le A\le2\) を二分する。\(r\) の箱を \([r_-,r_+]\)、\(A\) の箱を \([a,b_+]\) とする。先に \(D/r<K\) および上の \(C\) の必要条件を使い、残った \(r_-=0\) の箱はさらに分ける。

正の箱では \(c_-\le e^a/K_0,\ H_-\le h(r_+,a),\ p_-\le D(r_-,a)/K_0\) の有理下限を使い
\[
             w=\frac{H_--1}{2b_+},\qquad u=w+\frac{c_-H_-}{b_+}.
\]
\(\sqrt W\le1-Jx/(2A)\) と \(1/\sqrt W\ge1\) だから
\[
 \begin{aligned}
 B_*&\le(1-p/x)(1-Jx/(2A))-cH x/A\\
     &\le 1+w p_- -p_-/x-u x\\
     &\le B_+:=1+w p_--
       \begin{cases}
         p_-/r_++u r_+ & (u r_+^2\le p_-),\\
         2\sqrt{p_-u}& (u r_+^2>p_-) .
       \end{cases}
 \end{aligned}
\]
二行目では \(1-Jx/(2A)>0\) に注意すれば、各下限の代入が許される。最後は \(0<x\le r_+\) で和を最小化した。平方根は [二変数の検査](BLOCK.md) と同じ \(10^{-202}\) の格子で切り捨てる。

\(B_+\le0\) または
\[
 C(r_-,a)+D(r_-,a)(H_--1)
      -K_0\big[b_++(G_c(r_-,b_+)-b_+)\big]
               > K_0 b_+ B_+^2/(4c_-)
\]
なら (C62) は不可能である。単調性は [式 (C46)](BLOCK.md) による。この最後の検査は \(K\) を \(K_0\) で上から抑えたまま行える。\(r\) の辺を4倍した長辺を二分するだけで [全4,295枚](../logs/control_prefix.txt) が除外された。従って \(M>0\) の最大点はあり得ず、(C58) の結論が示された。

