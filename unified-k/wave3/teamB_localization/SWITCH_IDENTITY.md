# A prefix variation for each switch

At an active minimizing diagonal fix j=2,…,m. Scale F₀,…,F_{j−1}
by 1−t with costs fixed, leaving higher cumulatives unchanged.
Evaluate only the smooth ordered extension of the full raw tree
(the feasible direction here is t<0). In (a,Y) coordinates this
changes aⱼ at speed 1−aⱼ and every Yᵢ for i≥j at speed x.
Stationarity in aⱼ therefore identifies the t derivative with
∂S_raw/∂R_{j−1}. Away from stationarity add (1−aⱼ)∂S_raw/∂aⱼ
to this latter expression.

Use w,v for tree weights and values, n for raw, F=F_{j−1},
C=E(cⱼ), and write

    B(v) = F(v−cⱼ)₊ n(tⱼ(v))
           − fⱼ(v−cⱼ)₊² n'(tⱼ(v))/(1−aⱼ)
           − Σ_{0<i<j} fᵢ(v−cᵢ)₊ n(tᵢ(v)).

Omit zero terms. Use ordered row derivatives at ties. Then the
t derivative is exactly

    B(1) − (M+C) Σ_{nonroot v≤cⱼ} w
         + Σ_{nonroot v>cⱼ} w [B(v) − C(K+1−n(v))].

Indeed at fixed v the derivatives of E(v) and M are −E(min(v,cⱼ))
and C by integrating the CDF. Only cutoff j moves, with speed
−(v−cⱼ)/(1−aⱼ). Hence B is the derivative of the child sum
holding the child functions fixed but moving their arguments.
Differentiating E n = K E − M + child sum gives the local source
B(v)−C−(K−n(v))E(min(v,cⱼ)). Below or at cⱼ the entire child
sum is negated in B, reducing the source to −M−C. Propagating
the remaining derivatives multiplies each source by its tree weight.
At the root only the child sum enters. This identity reduces the
lower portion of the tree to its total mass, leaving a sign problem
over the higher nodes.

Python 3.12 with -B on verify_switch.py checks all 36 switches of
eight rational diagonal examples using forward hazard differentiation
and the ordered adjoint. These include the three k=8,9,10 witnesses.
