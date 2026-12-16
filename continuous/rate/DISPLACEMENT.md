# Certified parameter displacement and its second-order gain

This is a computational corollary of [SECOND-ORDER](SECOND-ORDER.md). In the top-normalized coordinates $\theta=(H,a)$, write $b_*=\nabla C_{\theta_*}$, $\mathsf M=\nabla^2 g_{\theta_*}$,
$$
 z_*=-\mathsf M^{-1}b_*,\qquad G_*=\tfrac12 b_*^\mathsf T\mathsf M^{-1}b_*.
$$
The following are strict rational enclosures, not a fit to finite-support optima:
$$
\begin{aligned}
0.43375338602458349&< z_{*,H}<0.43375338602458393,\\
0.29709092148962990&< z_{*,a}<0.29709092148963007,\\
0.08724637128292689&< G_*<0.08724637128292697 .
\end{aligned}
$$
In particular both continuous parameters of any attaining sequence are eventually **above** their limiting values. Allowing the parameters to move genuinely improves the order-$n^{-2}$ coefficient versus a fixed continuous optimum with equal loads: the coefficients are $D_{\theta_*}-G_*$ and $D_{\theta_*}$, respectively, for $n=k-1$. This computation does not itself evaluate $D_{\theta_*}$.

~~~sh
python3 verify_displacement.py
~~~

Use Python 3.10 or newer, standard library only, assertions enabled. The checker also verifies
$$
 \begin{split}
 -0.08690175753391817 &< C_H < -0.08690175753391815,\\
 -0.460461094866558 &< C_a < -0.460461094866557,\\
 0.081403733183285270 &<\mathsf M_{HH}< 0.081403733183285271,\\
 0.173659337592472545 &<\mathsf M_{Ha}< 0.173659337592472546,\\
 1.296356574074847432 &<\mathsf M_{aa}<1.296356574074847433.
 \end{split}
$$

## 1. Price sensitivity

Take the endpoint boxes of [FAMILY](../global/FAMILY.md), denoting its $w$ by $a$ as in [ER-MESH](ER-MESH.md). The physical-price equations are those used to check the leading coefficient, with all quantities now differentiated at $\theta_*$. The continuous ratio's two first derivatives vanish at this interior minimizer, so start its derivative components at zero. This is not an assumption that $g$ is constant on the enclosing box.

Write $L=H-1$, $p=L/(H-a)$, $E_a=ap$, $E_1=E_a+L\log((H-a)/L)$, $m=1-E_1$. On the active interval set $F=L/(H-r)$, $f=L/(H-r)^2$, and work backwards from $r=1$ to $r=a$ with $y=(1-r)/(1-a)$. In the following equations a dot is $-d/dr$; each right side is therefore multiplied by $1-a$ in the $y$ system.

First integrate $\dot E=-F$, $\dot w=T$, $\dot T=q_Q=wf/E$, starting at $(E_1,L,1)$. Here $T$ is the upper-tail mass including the high atom, $w$ is the first positive-part moment, and $q_Q$ the continuous buyer density. Save $T(a)$. The second pass repeats these equations and adds
$$
\begin{aligned}
 \dot Z_2&=2w,& \dot R&=-g E f,&\dot N&=-R/E^2,\\
 \dot d_0&=(g-N)q_Q,& \dot B&=(m+E)q_Q,&
 \dot I&=\sqrt{ f\left[TN+d_0+\frac{R}{E^2}
                  \left(\frac{2Z_2}{H-r}-w\right)\right]} .
\end{aligned}
$$
The respective data at 1 are
$$
 L^2,\qquad
 R_1=(1-g)mp+g[E_1-E_a p-L(1-p)],\qquad
 N_1=1-R_1[1/E_1-1/(E_1+L)],\qquad
 (1-g)(T(a)-1),\qquad H,\qquad 0 .
$$
Indeed $R=E^2N'$, so $R'=g E f$ by the active prefix equation. Its initial value at $a$ is $(1-g)mp$, and integrating by parts gives $R_1$ above. Above 1 the numerator $R$ stays constant and $N(H)=1$, yielding $N_1$. Thus at $y=1$ the ratio $I^2/(2B)$ and its two derivatives are precisely $C$ and $b_*$. The high atom has been included in $Z_2,T,w,B$ throughout.

## 2. Hessian without second-order integration

Use the normalized variables of FAMILY, now reserving $b$ without subscript for a scalar:
$$
 b=\frac a{H-a},\quad x=\frac{H-a}{H-1},\quad
 h=b+\log x,\quad s=1+h,\quad \bar m=(1+b)x-s,
 \qquad W=T(a).
$$
Here $x=e^{h-b}$. Put $\mathcal N=s+\bar m W$, $\mathcal U=s\log(h/b)+1-h+(b-1)W$, $A=g_*/(1-g_*)$, and $\Phi=\mathcal N-A\mathcal U$. The explicit mass representation in FAMILY gives
$$
 W_b=W-s/b,\qquad W_h=(W+1/(hx))/s.
$$
So
$$
\begin{aligned}
 \Phi_b&=-b x W+\bar m W_b-A(bW-s),\\
 \Phi_h&=1+(\bar m+h)W+\bar m W_h
       -A\{\log(h/b)+1/h+(b-1)W_h\}.
\end{aligned}
$$
Differentiate these two expressions once with respect to the physical parameters, using the $W$ jet from the sensitivity system. Let $J=\partial(b,h)/\partial(H,a)$. At the optimum $\Phi=0$ and both first derivatives vanish; hence
$$
 \mathsf M=\frac{1-g_*}{\mathcal N+\mathcal U}\,
 J^\mathsf T\frac{\partial(\Phi_b,\Phi_h)}{\partial(H,a)} .
$$
This follows by differentiating $g_\theta-g_*=(1-g_*)\Phi/(\mathcal N+\mathcal U)$. Both enclosures of the off-diagonal entry must overlap and can be intersected. The determinant is checked strictly positive before the two-dimensional solve.

## 3. Outward arithmetic and replay

One jet holds the value and both partial derivatives with respect to $(H,a)$, each in an integer interval scaled by $2^{-192}$. Differentiating the algebraic right sides by the product, quotient and square-root rules gives the ordinary differential equations for all three components on the common fixed interval. For logarithms use $\log x=\sum_{j\ge1}((x-1)/x)^j/j$ on $1<x<2$, with tail after 210 terms below $2^{-210}$. The larger logarithm uses $\log(h/b)=\log(h/(8b))+3(\log(3/2)+\log(4/3))$.

Taylor integration uses 160 steps, coefficients through degree 15 with a degree-16 remainder. On each step a trial tube for **every** component is accepted only after strict inclusion of the initial interval plus the step interval times the full interval vector field. The field is smooth on the tube: all denominators and square-root arguments are checked positive. The first-exit argument therefore bounds every exact trajectory and sensitivity there. Ordinary series products, reciprocal and square-root recurrences applied to the jets give Taylor coefficients by coefficient matching; the order-16 coefficient evaluated over the whole tube encloses the Taylor remainder after multiplication by the step to that power. Horner evaluation advances the enclosures. The tube radius guesses and enlargement loop affect only whether the checker terminates successfully, never the sign or precision certified.
