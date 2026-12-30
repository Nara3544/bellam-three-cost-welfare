# 補題 O　最小点での幅の狭義増加

[初期領域](BASE.md) (B4) と §6 のもとで、隣接停留式が成り立つなら
\(a_1<a_2<\cdots<a_m\)。[補題 R](RATIO.md) §§1–3 で導いた恒等式と曲率評価を先に使う。相対幅の結論は一切使わない。

## 1　最初の違反

初めて \(u=a_i\ge v=a_{i+1}\) となったとし、\(\mu=v/u\)、\(p=\sum_{j<i}a_j,\ q=r+p,\ Z=q+u,\ E=Z+v,\ S=Q-E\) とする。先行幅はすべて \(u\) 以下である。補題 R の \(W,M,R,D,f,g,L,X,Y,N,J,C_x,C_z\) は以下 \(K\) で割る。\(0\le D\le2e\) であり、同じ \(e\) は先行各段の直前でその段の物理区間にも使える。実際、曲率の更新を遡る際に生存率の下限を同じにし、対数和を \(q\) まで延長すればよい。

\(\rho=R(0)/q\in[0,1]\) に二つの下限を追加する。\(b=d/K\) とする。
\[
 \rho\ge \frac{b e^{-p}+r(1-e^{-p})+p-1+e^{-p}-e p(q+r)}q,\qquad
 \rho\ge b/q-\min(1/4,u/(r+u))(p-1+e^{-p}).
\]
最初の式は [一括証明](TAIL.md) (11) の単なる反復である。\(K\) で割って \(b\le r\) とし、\(a+e^{-a}-1\le a^2/2\) から正の項を捨て、積分損失は \(\int_r^q 2e z\,dz\) で抑える。後者は [初期領域](BASE.md) §6 の微分式を \(t=0\) で用いる。そこで (B5) と \(h_j n'_{j-1}(h_j)\le h_j/(q_{j-1}+h_j)\le u/(r+u)\) の双方を使う。\(p=0\) も許す。

## 2　符号を調べる量

記号 \(s,x,y,z,l,w,V,T\) は補題 R §3 と同じ。根 \(t=1\) で
\[
 g(1)=\frac{\rho-u e_x}{Z}\ge g_0:=\frac{\rho-u e}{Z},\qquad
 f(1)=\frac{\rho-u e_x+Z e_z}{Z^2}\ge f_0:=\frac{\rho-u^2 e/(Z+u)}{Z^2}.
\]
実際 \(e_x=-W[0,0,u],\ e_z=-W[0,u,u]\) で、
\(Z e_z-u e_x=\int_0^1 ((Z+u)t-u)D(ut)\,dt\) の負の重みだけに \(2e\) を掛ける。

根以外の \(t\) は \(0\le t\le\min(.67,S)\)。\(e_x=-W[x,x,z],\ e_z=-W[x,z,z]\) とすると
\[
\begin{gathered}
 0\le e_x,e_z\le e,\qquad -le/w\le L\le\rho q/((q+x)w),\\
 J\ge J_-:=1-vs\rho q/((q+y)w),\qquad
 Y\le Y_+:=\rho q/(q+y)^2,\qquad N\ge N_-:=-2evs/w .
\end{gathered}
\]
これは補題 R §4 の割差と \(R(y)\ge0,\ R'(\xi)=-(q+\xi)D(\xi)\) から従う。\(T\ge z\) より \(M(x)-W'(T)\ge1-wL+l e_z\) を使い、\(C_x,C_z\) を消去する。
\[
\begin{aligned}
 f(t)\ge{}&\left(t^2/w-s(t+vs)/(q+x)-s^2\right)L
 -s(t+vs)e_x/(q+x)\\
 &+ts[(1+vt/V)J_--v(Y_+-tN_-)]/V ,\\
 g(t)\ge{}&s+\left[t(t-s)-s(E+ut)-s(t+vs)u(l+t)/(q+x)+svt(l-t)/w\right]L\\
 &-s(t+vs)u(l+t)e_x/(q+x)+s(l+vt(l-t)/w)e_z
       +stv[J_--uvs(Y_+-N_-)]/V .
\end{aligned}
\]
\(f\) で \(t^2 e_z/w\ge0\) を捨てた。この2式の右辺を \(f_*,g_*\) とする。

\(C_*=C/[K(1-u)(1-v)]\) とし
\[
 F=(E+t) f_0+S f_*,\qquad B=(E+t)(g_0+C_*)+S(g_*+C_*).
\]
[order.cpp](order.cpp) は \(vF+(1-\mu)B>0\) または \(F>0,B>0\) を検査する。後者も前者を含意する。\(S>0\) のとき \(d\nu_{i+1}/S\) で積分し、\(\int(E+t)d\nu_{i+1}=S,\ h_0\ge\lambda_{i+1}(1)\) を用いる。\(S=0\) なら \(t=0\) で評価し \(E\) で割る。この結果
\[
 v\lambda_{i+1}(f)+(1-\mu)(C_*h_0+\lambda_{i+1}(g))>0
\]
が出る。これは (R) を \(-uK\) で割って移項した等式と矛盾する。

## 3　全域の検査

初期変数 \((r,p,u,\mu,t)\) はそれぞれ
\([.0149,.331],[0,.97],[0,.321],[0,1],[0,.67]\) の二進端点の箱で覆う。(B4) には丸め幅以上の余裕がある。\(S\ge t\) と
\[
 A=p+u+v+S,\quad .329\le A\le.97,\qquad
 A\le\log(1+(4.55r+A)/(1+r))-\chi(u)-\chi(v)
\]
を併用する。\(d,C\) は \(x\ge\chi(u)+\chi(v)\) による下界、\(K\) は 4.55 をわずかに超える上限を使う。どれも必要な方向にしか使わない。

\(\rho\) は下限と1だけでよい。実際、ほかの変数を固定すると、許容範囲 \(-le/w\le L\le\rho q/((q+x)w)\) の両端は \(\rho\) について一次で、検査する式も \((L,\rho)\) に関して一次である。両端で \(L\) は全区間を評価する。枝分けは閉区間の中点二分である。検査の節点数と深さは実行ログを参照。
