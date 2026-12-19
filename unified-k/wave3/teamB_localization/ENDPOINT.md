# Exact endpoint alternative at a minimizing staircase

Use the ordered active notation of ../../prover/DIAGONAL_TELESCOPING.md.
Write m=k−1, s=1−Y₁, Uᵢ=1−Pᵢ₋₁Yᵢ, and n for the raw recursion.
On [s,U_m] use only nonempty open segments cut by the costs. At
each right endpoint b take n'(b−) from inside that segment.

**Lemma.** The raw function is nondecreasing iff every such derivative
is nonnegative. In that case it is strictly increasing on every
nondegenerate segment and strictly concave in each segment interior.
The criterion is exact, even when the sufficient bound (13) fails.

Indeed on the first segment n=K−M/(qv), with positive derivative
and negative second derivative. Inductively, on a later open segment
the argument tⱼ(v)=cⱼ−ρⱼ(v−cⱼ), ρⱼ=fⱼ/Fⱼ₋₁, lies strictly between
cⱼ₋₁ and cⱼ for each included positive rank, and above s. Thus it
lies inside a single earlier segment. The formula is smooth there
and extends with one-sided derivatives to both ends. Put H=En.
Since E is affine on this segment,

    H'' = Σ_{0<cⱼ<v} fⱼ [−2ρⱼ n'(tⱼ)+ρⱼ²(v−cⱼ)n''(tⱼ)] < 0,
    (E² n')' = E H'' < 0.

Thus a nonnegative endpoint derivative forces strict positivity in
the interior, and n''=(H''−2E'n')/E<0 there. Continuity joins the
segments. Necessity follows by the one-sided difference quotient.
For a singleton domain there are no tests.

**Alternative.** At any interior minimizing diagonal use K=B/L=K_D.
Strict activation holds by ../../prover/PREFIX_REDUCTION.md §1.
Either every test passes and condition (A) of LOCAL_BARRIER.md holds,
or this seller alone refutes H4.

To prove the second branch, every tested endpoint on the diagonal
is cᵢ=Uᵢ₊₁ with i≤m−1. A negative left derivative gives a smaller
argument with strictly larger raw value. The canonical envelope
dominates raw throughout by induction on the recursion with nonnegative
coefficients, and is nondecreasing. It therefore strictly dominates
raw at this particular root child. Since all zᵢ are positive, the
canonical high score strictly exceeds the raw score 1. The strict
high failure yields a finite buyer by ../../../finite-support/THEOREM.md
(if the low test already fails use its witness). In the first branch
strict increase and telescoping prove (A), including zero endpoint
derivatives. This does not assert a sign at unknown minimizers.

For fixed seller every derivative is affine in K by recursion.
Testing both ends of any K interval certifies the whole interval.

## A finite local certificate

Suppose k≥3 and every endpoint derivative at a minimizing diagonal
is strictly positive. Additionally suppose the m−1 suffix derivatives
∂S_raw/∂Rᵢ of ../../prover/PROJECTION_AND_VARIATION.md (7) are
strictly positive there, taken from the ordered side at fixed s,a,K.
Then an entire neighborhood in seller coordinates is free of strict
high violations at K_D.

For unordered sellers use the alternative and LOCAL_BARRIER.md.
On the ordered side all old endpoint derivatives stay positive by
continuity of their rational segment formulas. A new short segment
can open from c_{m−1} to U_m. At its limiting left edge the derivative
from the right exceeds the old left derivative by K f_{m−1}/E(c_{m−1}):
the entering term in H' is f_{m−1}(K+n(c_{m−1})) and E' jumps by
f_{m−1}. Its right endpoint derivative thus stays positive as well.
The lemma identifies the canonical and raw scores throughout this
ordered neighborhood, using strict activation and the running maximum.
In a sufficiently small product box in (a,s,R), the suffix derivatives
remain positive by the ordered one-sided formulas (terms with a
vanishing parent gap extend from the same side). Increasing each Rᵢ
to 1 stays in the box. The resulting diagonal score is ≤1 by the
definition of K_D and telescoping, with strict improvement if any
Rᵢ was below 1. No Hessian or uniqueness assumption is needed.

## Regression

Run Python 3.12 with -B on verify_endpoint.py. For the fixed rational
k=8,9,10 witness sellers all endpoint slopes exceed 3 throughout
4≤K≤7. The checker also distinguishes a k=4 failure of the older
sufficient test from an actual negative slope at a different large-K
seller. The witnesses are not certified minimizers.

At both ends of each witness's stored odds bracket the minimum
ordered suffix derivative exceeds 0.16, by the existing exact adjoint
evaluator. These derivatives are also affine in K, hence the same
bound holds throughout each bracket.

For the opening last segment its formula uses the same set of m−1
positive costs all the way to U_m from the left. As U_m tends to
c_{m−1}, the entering child's derivative is multiplied by the
vanishing gap U_m−c_{m−1} and remains bounded by the rational
formula on the preceding segment. All earlier children remain in
their segment interiors. This gives exactly the right-hand limit used above.
