# Strict ordering of the penultimate pair in an activated diagonal

This is an exact consequence of the existing checked strict raw-slope theorem UNIFORM and ENDPOINT, not a new welfare lower bound. It concerns an adjacent pair with **exactly one higher hazard**, in the equal-profit threshold-tree family.

Use the notation of [LAST-SPLIT](../../../continuous/rate/LAST-SPLIT.md): $p_i$ and $P_i$ are partial hazard sums and products, $r=(1-x)/x>0$, $q=P_m$, $A=p_m$, $d=(1+r)(1/q-1)-A$, and $C=(1+r)/q$. Let $m=i+3$ and write the final three hazards as $(u,v,w)$. Assume $0<u,v,w\le3/10$, and a fixed comparison odds $0<K\le91/20$ with $D=d/K\le r$. No bound on other hazards is needed if UNIFORM applies. Write $e=r+p_i$, and let $n(t)=n_i(t)$ in LAST-SPLIT (2), the normalized raw coefficient for the common prefix of length $i$. The comparison score is $S_K=G-DH$ and $F_K=C-K S_K$. Transposing $u,v$ leaves $C,d,D,r$ unchanged.

**Theorem.** If $u>v$, transposing the pair strictly increases $S_K$ and lowers $F_K$ at the same comparison $K$. At equality $u=v=a>0$, the derivative of $F_K$ in direction $(u',v')=(1,-1)$ is strictly positive. At the original own odds $K=(C+dH)/G$, the same statements hold for the own odds, since $F_K=0$ first and $G>0$. Thus the penultimate pair is strictly ordered at any interior diagonal minimum in this range. For $k=8$, in zero-based indices this is $a_4<a_5$. Strict activation and the own-odds cap are guaranteed for a hypothetical sub-milestone minimizer by PREFIX_REDUCTION §1 and $204903/45097<91/20$.

## 1. Collapse the changed part of the root score

By LAST-SPLIT (5), only the contributions from these final three ranks can change:
$$
u n(0)+v n(u)+w n_{i+2}(0).
$$
The first two expressions use $n_{i+1}(0)=n_i(u)$ since the new term at their common endpoint has zero gain. Set $s=u+v-uv$, $z_u=u(1-v)$, and $z_v=v(1-u)$. At the highest root child the step corresponds to a normalized gain coordinate $p_i+u+v$. The edge to rank $v$ has zero gain. The edge to rank $u$ has gain $uv$ and invokes the earlier step at $z_u$. For ranks in the fixed prefix, the child argument and gain in LAST-SPLIT (2) coincide with those at input $s$ of $n_i$, because $(1-u)(1-v)=1-s$. Their sum is $(e+s)n(s)-(e+s)+D$. Consequently
$$
n_{i+2}(0)
=n(s)+\frac{uv[1+n(z_u)-n(s)]}{e+u+v}.
$$
The symmetric terms cancel upon swapping. Note $s$ may lie outside the physical interval $[0,u]$; LAST-SPLIT (2) defines its finite rational extension, and no sign or derivative at $s$ is used. Therefore, writing $m_s(a)=(n(a)-n(0))/a$ for the secant slope, the exact change is
$$
\frac{S_{K,\rm swap}-S_K}{uv}
=m_s(v)-m_s(u)-\frac{w[n(z_u)-n(z_v)]}{e+u+v}. \tag{1}
$$

## 2. Cumulative-kernel positivity

In the original vector (larger hazard $u$ put first), $0\le t\le u$ is one physical step for the prefix. Precisely, $n_i(t)=n_{\rm raw}(1-P_i x(1-t))/K$. UNIFORM gives positive slopes on the step, including its right endpoint from the left. Let $Q=e+t$ and $J=Q n$. Differentiating LAST-SPLIT (2) twice gives, for $h_j=a_jP_i/P_j>0$, $g_j=a_j-(1-t)h_j$ and $s_j=(1-t)h_j$,
$$
J''=\sum_{j\le i}h_j^2[-2n_{j-1}'(s_j)+g_jn_{j-1}''(s_j)]\le0,
$$
by ENDPOINT (empty sum equals zero). From $(Q^2 n')'=QJ''$, the function $h(t)=(e+t)^2n'(t)>0$ is nonincreasing throughout this physical interval. Put $f(t)=(e+t)^{-2}$. Then (1) is the integral $\int_0^u h(t)f(t)W(t)\,dt$ for
$$
W= \frac{u-v}{uv}\,\mathbf 1_{[0,v]}
-\frac{1}{u}\,\mathbf 1_{[v,u]}
-\frac{w}{e+u+v}\,\mathbf 1_{[z_v,z_u]}.
$$
Endpoints of these indicator intervals have measure zero. Let $J_0(t)=\int_0^t f(t')W(t')dt'$. Its only possible minima besides $0$ and $u$ are at $z_u$ when $z_u<v$: the bracket can only switch from negative to positive there. This follows since $0<z_v<v$, $z_u<u$ and $z_v<z_u$, while the first two indicator terms change sign only at $v$ and are constant on each side.

At the terminal $u$, the unpenalized integral equals $(u-v)/[e(e+v)(e+u)]$, and the integral of the penalty before multiplication by $w$ is $(u-v)/[(e+u+v)(e+z_v)(e+z_u)]$. Their ratio is
$$
\frac{(e+u+v)(e+z_v)(e+z_u)}{e(e+v)(e+u)}
\ge(1-u)(1-v)\ge49/100>w.
$$
At a potential interior minimum $z_u<v$, the unpenalized integral is $(u-v)z_u/[uv\,e(e+z_u)]$. The unweighted penalty is the same as above, giving ratio $(e+u+v)z_u(e+z_v)/(uv\,e)\ge 1-v>w$ using $z_u=u(1-v)$, $e+u+v\ge v$ and $e+z_v\ge e$. Thus $J_0(t)\ge0$, and
$$
J_0(u)\ge(1-30/49)\frac{u-v}{e(e+v)(e+u)}>0.
$$
Integration by parts yields $\int_0^u h(t) f(t) W(t)\,dt=h(u)J_0(u)-\int_0^u h'(t)J_0(t)dt\ge h(u)J_0(u)>0$. Strictness at $u=v$ follows by dividing by $u-v$ first: the right side still has the positive lower limit $h(a)(1-30/49)/[e(e+a)^2]$. This gives a strictly positive directional derivative of $F_K$ toward $(a+\varepsilon,a-\varepsilon)$, by comparing opposite permutations along that direction. Here $A,q$ (hence $C,d,D$) have zero first derivative at equality; one can equivalently freeze $D$ along this calculation. In detail, if $g(\varepsilon)=S_K(a+\varepsilon,a-\varepsilon)$ with the rest fixed, then $[g(-\varepsilon)-g(\varepsilon)]/(2\varepsilon)\to -g'(0)>0$.

The fallback $i=0$ has $J''=0$ and $h=D>0$, so no exception is needed. The replay tests the normalized full-tree identity and the exact difference formula, including high endpoints, and separately checks both already verified algebraic lower constants. It does not supply the universal argument.
