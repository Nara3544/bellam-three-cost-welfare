# Paying for the extra low cost from the seven-cost slack

Assume the inactive attaining branch of README with l=2 and five live
positions. Use seven-cost/INACTIVE-ONE notation, q=F(c₂), and write
c=c₁, b=c₂, Q=f₀/q, u=f₁/q, v=f₂/q, w=uc+vb.
Assume K≤k=568/125 and the running score ceiling K+1.
Let T=462573/100000 (seven-cost cone parameter), H the actual seller
mean, and h=H/(KqQ). By LIVE_BLOCK h<c and b≤the first live cutoff.
The aligned five live positions have exactly the same algebra as §1
of INACTIVE-ONE: only the low cumulative q and low mean w enter.

**Sufficient exclusion.** It suffices that

    k u (b−c)(1−h/c)/(b−w) < T−k.                         (1)

Indeed n(c)=K(1−h/c). For every buyer value up to b the only
possible nonzero shading term is from c, with coefficient at most
n(c) since its cutoff is at most c. On [c,b] the resulting upper
raw score K+[u(z−c)n(c)−H/q]/[Qz+u(z−c)] increases: the derivative
numerator is u Q c n(c)+(Q+u)H/q. At c this agrees with n(c),
which bounds earlier scores. Consequently

    n(b) ≤ K−H/[q(b−w)] + u(b−c)n(c)/(b−w).

Put a=1−w/first_live_cutoff. Since Q≤1−w/b≤a,
the two coefficients n(c), n(b) are strictly below
T−H/(qa c), T−H/(qa b), respectively, by (1). Replacing H
by the smaller aligned mean preserves these inequalities.
For each low cost d in {c,b} use t_d as in INACTIVE-ONE §2
with d replacing c. The comparison coefficients T(1−t_d)
are nondecreasing and the actual coefficients are positive.
At each aligned cutoff the §2 shading bound is thus the sum
of the two one-cost expressions with weights uc/w and vb/w:
the mass factor q w/d in that proof times its weight equals
the actual atom mass. Each summand is concave in t_d because
U_i>0. Jensen gives the original bound with the *same* weighted
average t for every cutoff. Apply §§3 onward unchanged. The
raw comparison has strict slack T−K from its constant term,
hence J<1, contradicting attaining high equality.

In particular Q>51/64 (PREFIX_BUDGET) gives u/Q<13/51 and
b−w≥Qb. Thus c/b≥93/100 suffices, since
(568/125)(13/51)(7/100)<T−k. This is conditional on the
upstream reduction and seven-cost cone. It leaves smaller c/b
when (1) fails. No new subdivision is claimed.
