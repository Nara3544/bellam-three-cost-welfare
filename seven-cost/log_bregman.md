# Strong ordered radial lower bound from logarithmic curvature

This is an auxiliary analytic inequality, not by itself global localization. It concerns the **unrelaxed forced majorant** of the canonical true score. Use index \(i=1,\ldots,m\), \(m=6\), \(0<a_i\le1/4\), \(\sum_i a_i\le3/4\), and \(K>0\). Define \(P_i=\prod_{j\le i}(1-a_j)\), \(P_0=1\), \(q=P_m\), \(p_i=P_m/P_i\). Let \(W_i=a_i Y_i\), \(V=1+\sum W_i\), and:
\[
 z_i=\frac{1-Y_i+\sum_{j\le i}W_j}{V},\quad
 r_{m+1}=1,\quad r_i=(1-a_i)r_{i+1}+a_i z_i,\quad
 \ell_0=\frac{\sum_i a_i P_{i-1} z_i}{Kq},\qquad
 \ell_i=(1-a_i)\ell_{i-1}+a_i z_i.
\]
The latter expression for \(\ell_0\) is not restricted to a fixed \(V\) slice: telescoping gives \(r_1=1/V=q+\sum_i a_i P_{i-1} z_i\), and \(\ell_0=(r_1/q-1)/K=(q^{-1}-V)/(KV)\). Nonincreasing positive profits \(Y_i\) imply \(r_{i+1}\ge z_i>0\), and \((1+a_i)z_i\ge z_{i-1}+a_i r_{i+1}\) for \(i>1\). The normalized exact forced deficit is
\[
 R=1/K-\sum_i a_i+\ell_m+\sum_i\ell_{i-1}
 \left[\frac{a_i}{z_i}+\frac{x_i^2}{1-x_i}\right],\qquad
 x_i=a_i(r_{i+1}/z_i-1)\in[0,1).
\]
The true forced score \(F\) satisfies \(1-F=qKV R\). In particular the sign of \(R\), not \(F\), is relevant when \(V\) changes. To verify the formula directly, write \(X_i=\sum_{j<i}W_j\), \(D_i=1+X_i-Y_i\), \(Z_i=D_i+W_i\), \(L_i=KV\ell_i\), \(E=V-1\), and \(B_i=E-X_i-W_i\). The original forced-score formula gives
\[
 1/q-F/q=1/q-K\sum_i(W_i+a_iB_i)+\sum_i L_{i-1}(W_i/D_i+a_iB_i/Z_i).
\]
On the other hand \(\sum (L_i-L_{i-1})=\sum a_i(KZ_i-L_{i-1})\), \(V+L_0=1/q\), \(V-Z_i=B_i+Y_i\), and \(W_i/D_i=W_i/Z_i+W_i^2/(D_iZ_i)\). These identities yield \(1/q-F/q=KV R\), since \(x_i=W_i/Z_i\).

## Strict log convexity after subtracting affine residual

For \(a\in(0,1/4]\), \(x=a(e^u-1)\in[0,1)\), and \(f(u)=x^2/(1-x)\), differentiation gives
\[
 \frac{(f')^2}{f''}-f
 =\frac{x^2[a(x^2-4x+2)-x^2]}{(4x+2a-3x^2+x^3)(1-x)}\le a/12.
\]
Here \(f''>0\). Only the case of positive numerator needs a bound. Divide by \(a\), use \(a\le1/4\) to replace \(-x^2/a\) by \(-4x^2\), and drop \(2a\) from the denominator, yielding
\[
 \frac{x(2-4x-3x^2)}{(4-3x+x^2)(1-x)}\le1/12.
\]
The latter polynomial inequality is \(4-31x+52x^2+35x^3\ge0\). The polynomial is at least \(3/64+(25/16)(x-1/4)+52(x-1/4)^2>0\) by its second derivative and evaluation at \(1/4\). Thus \(f+a/12\) is log convex and nondecreasing on its domain \(u\ge0\). It extends to \(u<0\) as the constant \(a/12\), remaining nondecreasing and log convex (the first derivative from the right at 0 is zero). This extension is useful because \(r_{i+1}\ge z_i\) need not hold along an arbitrary log segment; only the endpoints need physical feasibility.

Set \(\delta_i=a_i/12\). Expanding the recurrences gives
\[
 \ell_m-\sum_i \delta_i\ell_{i-1}=\sum_i\beta_i z_i,\qquad
 \beta_i=a_i\left[\frac{13p_i-1}{12}+\frac{(13q-1)P_{i-1}}{12Kq}\right]>0.
\]
Indeed \(\sum_{j>i} a_j\prod_{i<h<j}(1-a_h)=1-p_i\), and the analogous full sum equals \(1-q\). For strict positivity, use \(p_i\ge q\ge1-\sum a_i\ge1/4\).
All \(r_i,\ell_i\) are positive affine polynomials in \(z\), with nonnegative coefficients; after putting \(v_i=\log z_i\), the log of each polynomial is a log-sum-exp. Therefore \(\ell_{i-1}a_i/z_i\) is log convex. Also \(u_i=\log r_{i+1}-\log z_i\) is convex in \(v\) and the extended \(f_i+\delta_i\) is nondecreasing and log convex, so \(\ell_{i-1}(f_i+\delta_i)\) is log convex. Consequently \(R-\sum\beta_i z_i\), with the just-described differentiable extension, is convex in all \(v_i\), wherever each \(u_i<\log(1+1/a_i)\). This domain is convex and contains every log segment joining physical \(z,z^*\).

For a diagonal reference \(z^*\) (all profits equal) and \(g_i=\partial R(z^*)/\partial z_i\), put \(y_i=z_i^*\log(z_i/z_i^*)\). Convexity just proved yields
\[
 R(z)\ge R(z^*)+\sum_i g_i y_i+\sum_i\beta_i z_i^*
 [\exp(y_i/z_i^*)-1-y_i/z_i^*].
\]

## Exact radial penalty

Let \(b_i=1+\sum_{j>i}a_j\), \(H=\sum_i b_i g_i\), and define
\[
 G_j(g)=g_j+a_j\sum_{i<j}g_i,\qquad
 \mu_j(g)=\sum_{i\ge j}G_i(g)-\frac{\sum_i G_i(g)}{b_1}\sum_{i\ge j}a_i\quad (j>1).
\]
The linearized ordered constraints hold for the log displacement \(y\). Specifically put \(\delta r_{m+1}=0\), \(\delta r_i=(1-a_i)\delta r_{i+1}+a_i y_i\), \(u_i=y_i-\delta r_{i+1}\); then \(u_i-u_{i-1}\ge0\) for \(i>1\). To prove it, take log of the positive right side of the ordered inequality, divide by the diagonal equality at \(z^*\), and apply the weighted arithmetic/geometric mean inequality (equivalently tangent of log-sum-exp). The resulting condition is \((1+a_i)y_i\ge y_{i-1}+a_i\delta r_{i+1}\), as needed. Telescoping gives \(\delta r_{i+1}=\sum_{j>i}a_j u_j\), and hence for any \(w\)
\[
 w\cdot y=\frac{\sum_i b_i w_i}{b_1}y_1+
 \sum_{j>1}\mu_j(w)(u_j-u_{j-1}).
\]

For any vector \(k\) satisfying \(\sum b_i k_i=H\), \(\mu_j(g-k)\ge0\) for all \(j>1\), and \(c_i=k_i/\beta_i<1\), one has
\[
 R(z)\ge R(z^*)-\sum_i\beta_i z_i^*\Phi(c_i),\qquad
 \Phi(c)=c+(1-c)\log(1-c).
\]
This follows by replacing \(g\cdot y\) by \(k\cdot y\), then minimizing each coordinate independently: the minimum is attained at \(y_i/z_i^*=\log(1-c_i)\). Since \(\Phi(0)=\Phi'(0)=0\) and \(\Phi''(c)=1/(1-c)\), the loss is at most
\[
 \frac12\sum_i \frac{z_i^* k_i^2}{\beta_i(1-\max(c_i,0))}.
\]
The all-coordinate choice \(k_i=H\beta_i b_i/(z_i^* Q)\), \(Q=\sum_i\beta_i b_i^2/z_i^*\), yields the simpler loss bound
\[
 \frac{H^2}{2Q(1-\max_i\max(c_i,0))}.
\]
For \(H\le0\) the denominator is \(2Q\). All conditions and the last bound involve only rational operations in the hazards and diagonal reference switch. Thus a dyadic interval proof in six hazard dimensions can choose a rational per-box diagonal trial, verify the multiplier signs and bound the radial loss, without having to localize the actual switch first.

## Matched-\(z_1\) contact and spread

If instead \(z_1^*=z_1\), the radial term in \(g\cdot y\) vanishes irrespective of \(H\), so already \(\mu_j(g)\ge0\) suffices to dominate by the matched diagonal. Let \(s=1-Y_1\), \(t=1-\sum W_i/\sum a_i\), \(A=\sum a_i\). The matching diagonal switch is rational:
\[
 s^*=\frac{(1+A)z_1-a_1}{1-a_1+A z_1},\qquad s\le s^*\le t.
\]
Indeed \(z_1^{\rm diag}(u)=[u+a_1(1-u)]/[1+A(1-u)]\) is increasing and the actual \(z_1=[s+a_1(1-s)]/[1+A(1-t)]\) lies between its values at \(s,t\). The \(u_i-u_{i-1}\) tangent slacks are at least \(\frac{z_i^*}{z_i}\frac{Y_{i-1}-Y_i}{V}\). Indeed the exact physical gap \((1+a_i)z_i-z_{i-1}-a_i r_{i+1}\) is \((Y_{i-1}-Y_i)/V\); applying the weighted log-sum-exp tangent gives slack at least \((1+a_i)z_i^*\log([(1+a_i)z_i]/[z_{i-1}+a_i r_{i+1}])\), then use \(\log(1+h)\ge h/(1+h)\). This supplies direct localization of \(Y_{i-1}-Y_i\) whenever the diagonal contact deficit and \(\mu_i\) have certified bounds.


The matched profile also gives a cancellation-free exact coordinate formula. Write \(\Delta_i=(Y_{i-1}-Y_i)/V\), \(B_j=\sum_{h\ge j}a_h\), and
\[
 C_{ij}=
 \begin{cases}
 B_j(b_1-b_i)/b_1,&i<j,\\
 b_i(1-B_j/b_1),&i\ge j .
 \end{cases}
\]
Then \(z_i-z_i^*=\sum_{j>1} C_{ij}\Delta_j\) and \(\mu_j(g)=\sum_i C_{ij}g_i\).
Indeed the linear physical recurrences and the exact order gaps give
\(z_i-z_i^*=\sum_{\ell=i}^m a_\ell v_\ell+(1-a_i)v_i\) with
\(v_i=v_1+\sum_{h=2}^i\Delta_h\), and the matched first coordinate gives \(v_1=-\sum_{j>1}(B_j/b_1)\Delta_j\). Interchange sums to get the coefficients. All \(C_{ij}\ge0\) and \(C_{1j}=0\). Thus \(z_i\ge z_i^*\), removing the typically most variable derivative \(g_1\) from the multiplier certificate. It also gives
\[
 0\le u_i-u_{i-1}\le (1+a_i)(z_i-z_i^*).
\]
For the upper bound use \(y_i\le z_i-z_i^*\) and \(y_j\ge0\) in the exact linearized slack formula.


Activity strengthens the spread constraint. At an active true profile \(Ks+V\ge1/q\), and matched \(z_1\) gives \(V=[a_1+(1-a_1)s]/z_1\). Hence
\[
 s\ge \sigma:=\max\left\{\frac1{37},\frac{z_1/q-a_1}{Kz_1+1-a_1}\right\}.
\]
When using \(\sigma\), the already verified outer switch bound \(s>1/37\) is assumed. Unphysical matched trials with \(\sigma>s^*\) can be removed. Moreover the aggregate budget is
\[
 \sum_{j>1}B_j\Delta_j
 =\frac{1+A(1-s)}{V}-1
 =\frac{b_1(s^*-s)}{V^*[a_1+(1-a_1)s]}
 \le\frac{b_1(s^*-\sigma)}{V^*[a_1+(1-a_1)\sigma]}
 =J.
\]
Here \(V^*=1+A(1-s^*)\). The middle identity uses \(z_1=[s^*+a_1(1-s^*)]/V^*\); after multiplying out, the terms in \(ss^*\) cancel. Omitting \(V^*>1\) in the denominator of the last expression is a valid weaker upper bound, not an equality. For \(m_j=\max(0,-\mu_j)\), the lower bound on the linear contribution is then
\[
 \sum_{j>1}\mu_j T_j \ge
 -J\max_{i>1}\left[\sum_{j>1}m_j(1+a_j) C_{ji}/B_i\right].
\]
Proof: \(0\le T_j\le(1+a_j)\sum_i C_{ji}\Delta_i\) by matched-coordinate dominance, and the indicated linear program is bounded by the maximum coefficient per unit budget. This bound only needs seven diagonal trial parameters. Taking its maximum with the separable curvature lower bound is legitimate. The latter pays at most \(\sum_{j>1} z_j^*[(1+a_j)m_j]^2/(2\beta_j)\), since for \(y_j\ge0\), \(\exp(y_j/z_j^*)-1-y_j/z_j^*\ge y_j^2/(2(z_j^*)^2)\).


A fully global alternative can also tolerate a few negative \(\mu_j(g-k)\) in the approximate stationary reference. Set \(m_j=\max(0,-\mu_j(g-k))\), \(m_1=m_{m+1}=0\), and \(w_i=(1+a_i)m_i-m_{i+1}-a_i\sum_{1<j<i}m_j a_j\prod_{j<h<i}(1-a_h)-k_i\). Since \(T_j\ge0\) and \(g\cdot y=k\cdot y+\sum \mu_j(g-k)T_j\ge k\cdot y-\sum m_jT_j=-\sum w_i y_i\), use the same scalar exponential minimization with \(c_i=-w_i/\beta_i\). A rational interval code may choose any conservative \(m_j\) greater than these exact nonnegative penalties; the negative neighbor terms in \(w_i\) must include that same constant. This removes the need to insist on perfectly signed multipliers far from contact.


For the optional quick compensated-multiplier check in the adaptive implementation, if \(A\le3/4\), then \(0\le C_{ij}\le b_i\). For \(i\ge j\) this follows from \(0\le 1-B_j/b_1\le1\); for \(i<j\) use \(C_{ij}\le b_1-b_i\le A<1\le b_i\). Thus for \(v_i=\beta_i b_i/z_i^*>0\),
\[
 0\le\mu_j(v)=\sum_i C_{ij}v_i\le\sum_i b_i v_i=Q.
\]
For \(k=H v/Q\), this implies \(\mu_j(k)\le\max(H,0)\). Therefore a verified lower bound \(\mu_j(g)\ge\max(H,0)\) suffices to assert \(\mu_j(g-k)\ge0\) pointwise. In intervals, compare each \(\mu_j(g)\) lower endpoint to the positive part of the upper endpoint of \(H\). This optional test affects efficiency only, not the acceptance predicate underlying the original source.
