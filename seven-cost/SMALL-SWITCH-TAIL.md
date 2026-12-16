# Sharpening the small-switch exclusion to 1/38

Use the inequalities in [SMALL-SWITCH.md](SMALL-SWITCH.md), separating the first cost from the other five. Write $R=38$, $K_*=462573/100000$, $a=a_1$, $b=\sum_{i=2}^6 a_i$, $m=a(1-s)$, $n=\sum_{i=2}^6W_i=b(1-t)$, $S=m+n$. Put
$$
 q_0=(1-a)(1-b/5)^5,\qquad
 r=\frac{1/q_0-1-a-n}{K_*-a}.
$$
If $s\le1/R$, then $a+b<1/2$ by the same AM–GM activation check evaluated at $1/2$. Also $q\le q_0$, and $K_*s\ge d\ge 1/q_0-1-a-n+as$, so $s\ge r\ge0$, $d\ge K_*r$, and $t\ge s\ge r$. The lower endpoint of $r$ is obtained at the lower endpoints of $(a,b,t)$, since $1/q_0-1-a-b(1-t)$ increases separately in all three variables.

Restrict the Jensen and logarithmic integrals of the two-variable proof to the tail $i=2,\ldots,6$. The weighted average of $X_i$ in that tail is at most $u=m+2n/5$. The step-function integral begins at $m$, so
$$
 L'=\sum_{i>1} W_i/D_i\ge L_0'=5[(1+n/(m+t))^{1/5}-1].
$$
The first term has $G_1=0$, $W_1/D_1=m/s\ge (R-1)a$. Therefore a sufficient upper bound for the total score is
$$
 q_0\left[K_* S+(K_*+1)\left(\frac{R\,n}{R-1}
  \left(\tfrac25u+\tfrac35\frac{ut}{u+t}\right)-rn\right)
  - K_*r[(R-1)a+gL'_0]\right],
 \qquad g=1-\frac{(K_*+1)Rt}{K_*(R-1)},
$$
provided $g\ge0$. For a coarse alternative use $G_i/D_i\le1$ in the tail and retain the first penalty only, which gives $q_0[K_* S+(K_*+1)n-K_*r(R-1)a]$. The product bounds apply directly when the brackets are nonnegative, and otherwise the negative upper bound before replacing $q$ already excludes a violation.

[The integer checker](verify_small_switch_tail.py) uses the cube $0\le a,b\le1/2$, $0\le t\le1$, directed integer arithmetic on the $2^{-36}$ grid, and 24 lower bisections of the fifth root. Positive occurrences of $m$ use $a(1-r)$ as an upper bound. For $L'_0$ the numerator uses a lower $n$ and denominator an upper $m+t$. No upper bound on the true root is needed as each proposed lower endpoint is checked directly. Both children of each split must pass. Python with assertions enabled gives PASS 38, 13,317 leaves, depth 32, 26,633 calls.
