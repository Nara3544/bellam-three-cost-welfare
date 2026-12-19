# A joint prefix and tail bound at a strict split

In TAIL_MOTION's full-activation setting, for every k≥8 the
last strict split satisfies t<17/100. We use TAIL_MOTION's
t<3/10 and B>1/10. We need only the prefix deficit argument
of SPLIT_CAP, not either of its numerical conclusions.

## Retain both parts of the tree

Use SPLIT_CAP notation and suppose T=17/100≤t<M=3/10.
Let W be the tracked mass of TAIL_MOTION. Choose all tail
children at maximizing arguments ≥U, possible by the cutoff
comparison there. All direct prefix children are untracked.
Write P for a lower bound on their total weight. Thus

    H≥W+P,     0<W≤B/D.

At each tracked node the price-motion source excluding the
mean derivative is at least

    d−K(1+t)+N+(1+t)(n(v)−N)

since all prefix child scores are ≤N. The sum of w(n(v)−N)
over tracked nodes is at least B(R−N)/(s+Z), just by keeping
direct tail children. Their normalized denominators are at
most s+Z by the high cutoff block formula of TERMINAL_GLOBAL.
Hence the nonpositive derivative implies

    B(R+P)+(1+t)B(R−N)/(s+Z) ≤ W[K(1+t)−d−N−B].

The bracket must be positive. Replace W by B/D and cancel:

    DP+B+DR+N+ρ(R−N)+Kh−K(1+t) ≤ 0,   ρ=D(1+t)/(s+Z).   (1)

Taking R≥N≥K(1−h/D) yields

    h ≥ D[s+(DP+B)/κ]                                     (2)

for any odds upper bound κ≥K. Alternatively use the exact
high equality C+KI=tN+BR. For 0≤a≤min(1,(Dt+ρZ)/B),

    DR+N+ρ(R−N) ≥ (D+a)(C+KI)/Z + (1−a)N.

Indeed the two sides have equal coefficient sums and the
left has the larger coefficient of R. Consequently

    (DP+B+(D+a)(1+1/Z))/κ − t − a
       + h[(D+a)/Z+1−(1−a)/D] + (D+a)I/Z ≤ 0.             (3)

## Finite corrections

When m is an upper bound on the number of positive costs use

    L=log(1+t/s),    P=L+L²/(2m).

The left rectangle for each direct prefix block has weight
at least its width divided by s plus the preceding gain
(i.e. denominator s+p). This is exp(ΔL)−1 for the log
increment. Sum the quadratic Taylor bounds and use Cauchy.
Also, writing A for the sum of hazards, we have

    log C ≥ A+A²/(2m),
    A ≥ min(Z,M)/(1−h)+(Z−M)₊/(1−max(s,h)).

This follows from z_i=a_i Y_i, all Y_i≤1−h, and tail Y_i≤1−s.
For unbounded m omit both quadratic corrections.

## Reproduction

Run python3 -B verify_split_joint.py. The three (κ,m) regimes
are (4.55,8) for k=8,9, (4.44,11) for k=10..12 and
(4.36,∞) for k≥13. The first odds bound is from TERMINAL_GLOBAL.
For the others the checker constructs diagonal sellers with
10 and 13 costs. The normalized gain of edge j is
u=a_j(x−(1−v)/P_j) and the cutoff is 1−xP_j−P_{j−1}u,
where P_j is survival, unrelated to the weight bound above.
The recursion adds u times the child score to K E/q−d at
nonroots, then divides by E/q. Its root is q times the sum
of u times child scores. Truncating after four levels, ignoring
remaining child contributions and rounding every returned
nonroot score down to a multiple of 10⁻⁸ gives lower bounds
by nonnegativity and the envelope definition. A root result
above one rules out the target by finite-support/THEOREM.
The same witnesses remain available at all larger k.

Use box endpoints [z,Z_high],[s_low,S]. As in SPLIT_CAP, refine
the lower h bound five times, now with the finite corrections.
For fixed lower h and s the exponent as a function of Z has
slope at least one, so subtracting Z after exponentiation
preserves monotonicity. At (2) lower DP+B by

    (S+T)P(T,S)+z−T.

Indeed (s+t)P(t,s)−t increases in t and decreases in s.
For the linear log term the derivatives are L and L−t/s.
For the squared term the s derivative has sign L−2t/s.
A positive Taylor sum for 2 atanh supplies the lower log.
After (2) round h down to five decimal places.

In (3) use P(T,S), B≥max(1/10,z−t) and
a=min(1,(s_low+T)[T+z(1+T)/(S+z)]/(Z_high−T)).
This a is admissible because D≥s_low+T, B≤Z_high−T and
Z/(s+Z)≥z/(S+z). All D substitutions use s_low+t, all Z denominators Z_high.
For each h endpoint the lower expression is concave in t
on either side of z−1/10, so test both ends and the interior
break if present. Use I=0 first, then the twelve slices of
SPLIT_CAP. Observed box counts 2385, 431, 811. This is a
necessary condition only and does not exclude smaller splits.
