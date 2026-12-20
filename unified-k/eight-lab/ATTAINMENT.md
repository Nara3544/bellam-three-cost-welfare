# Attainment below the seven-cost guarantee

Let γ₈ and γ₇ denote the adverse-tie welfare infima over independent
laws with at most eight and seven seller costs, respectively. If
γ₈<γ₇, an eight-cost adverse pair attains γ₈. It can be normalized
to have seller minimum zero, largest buyer value 1 and every seller
cost strictly below 1. This reduction supplies the existence
hypothesis for arguments about an attaining pair. The same conclusion
already follows from [ADJACENT §§1–2](../../continuous/ADJACENT.md).
The proof here works directly with the finite counterexamples and
spells out the bound that prevents a zero benchmark.

## Normalized counterexamples

Write β=1−γ₈. Fix a loss level λ₀ with 1−γ₇<λ₀<β and take
λ_n∈[λ₀,β) converging to β. For each n, there is a strict
failure at λ_n. It has eight distinct costs of positive mass
by the seven-cost theorem. Subtracting the minimum as in
seven-cost SHARP §3 preserves strict failure. For the shifted
seller, conditioning away the top cost rules out a low-test
failure by the seven-cost guarantee and the low-witness
converse in finite-support THEOREM.

The high-witness construction in that theorem therefore gives
a finite buyer with a top value above the top seller cost and
all descendants at or below that cost. Divide all values and
costs by the high value. For each n we now have costs in [0,1),
a finite buyer with at most 128 values in [0,1], and strict loss
fraction greater than λ_n at every reserve.

## A uniform lower bound on the benchmark

Use the high-witness measure before normalizing its mass, so
the weight at 1 is one. Let B_low be its first-best contribution
from all other values. The seven-cost reserve guarantee applied
to the conditioned seller and the low buyer measure gives a
reserve with original low loss at most (1−γ₇)B_low. Indeed the
unconditional loss is the conditioning probability times the
conditional loss, and the first-best benchmark is at least that
probability times the conditional benchmark. We may choose a
reserve no larger than c₇ since every reserve ≥c₇ gives the same
low loss. To avoid any assumption that the supremum is reached,
one may use any lower bound g<γ₇ with 1−g<λ₀ in this step.
If there are no descendants, take reserve zero.

The first-best contribution from the high value is 1. At this
reserve strict failure implies high loss greater than
λ_n+(λ_n−(1−g))B_low, hence greater than λ₀. For any 0<e<1
and any R≤c₇ the high loss is at most 1−(1−e)F(e).
If R≤e, the bid e is feasible with profit (1−e)F(e).
An optimal bid's trade probability is at least its profit
at value 1, and missed gain is at most missed probability.
If e<R≤c₇, a positive-profit bid exists at c₇ and every such
optimal bid trades with all costs ≤e. This also proves the bound.

Markov's inequality gives 1−(1−e)F(e)≤e+M/e, where M is the
normalized seller mean. Taking e=λ₀/2 shows
M>λ₀²/4 throughout the sequence. In particular the normalized
probability laws have a benchmark bounded away from zero.

## The limit with moving costs and adverse ties

Pad buyer vectors to 128 slots, and pass to a joint subsequence
of the buyer and seller probability and location vectors.
The benchmark is continuous on these compact finite-dimensional
sets and remains positive. We verify upper semicontinuity of loss
at each fixed reserve R, including where seller atoms merge or
a cost crosses R.

Fix a convergent buyer slot v_n→v. To bound loss from above,
pass to a subsequence realizing its limsup and with a fixed set
of traded labels. If an action trades, its price lies in [R,v_n],
so pass to a limiting price p there. Every traded label has
limit cost at most p. Every positive-profit bid b at the limit
can be approximated from above by feasible prices approaching
b that include every label with limit cost ≤b. Use the maximum
of b and their current costs. Since b<v and b≥R, the profits
of these bids have liminf at least the profit at b. Opt-out is
always available. Thus the liminf of optimal profits is at least
the limit optimum.

If the limit optimum is positive, eventually the chosen action
trades and p<v. Including all labels of limit cost ≤p gives a
feasible bid at p. Its profit is at least the limiting chosen
profit, which is at least the limit optimum. Both inequalities
are equalities. In particular no positive-mass label with limit
cost ≤p was omitted, since p<v. The limiting trade set is hence
that of an optimal limit bid up to zero-mass labels. Its loss
is at most the adverse loss. If the limit optimum is zero,
the adverse buyer opts out and loses all available gain, which
also bounds the limiting losses by continuity of available gain.
This proves the asserted semicontinuity regardless of a tie
at a reserve or merge of adjacent costs.

Summing over the finitely many convergent buyer slots and using
the nonnegative limiting probabilities gives the same bound for
expected loss. The subsequence of distributions was chosen before
fixing R, and the argument applies to every R. The limit pair
therefore has loss at least β times first best at every reserve.
By the definition of β it attains γ₈. The arithmetic uses the
adverse-tie rule throughout.

If any seller mass vanished or costs merged, the limit would
have at most seven seller costs, contradicting γ₈<γ₇. In
particular its mass at cost zero is positive. If its last cost
were 1, all buyers would be in the low prefix and the same
conditioning would give welfare at least γ₇. Similarly the
buyer must have positive mass at 1, since all remaining slots
are at or below the limiting last cost. Thus this pair has the
claimed strict inequalities at its support boundaries.

## High equality at the attained odds

For the attaining seller take λ=β and K=(1−β)/β. The
canonical test passes at these odds. Its low condition is strict.
If N(c₇)≥1, the low converse (E) gives a nonzero low witness
with loss at least β times its first best for every reserve.
This contradicts the strictly higher conditional seven-cost
guarantee. Therefore N(c₇)<1.

The canonical reserve law now gives strictly smaller expected
loss than β times first best for the top buyer value if its
high inequality is strict. It gives loss at most β times first
best to every other buyer slot. Since the top slot has positive
mass, a strict high inequality would contradict attainment.
Thus the high score at 1 equals one. At those odds, replacing the
buyer by the normalized high-witness measure built from (E)–(F)
also gives an attaining pair. The high equality makes the total
slack nonnegative at every reserve by the same cancellation as in
ADJACENT §2. The descendants are at or below the final cutoff,
which is strictly below c₇ because the full bid at c₇ strictly
beats every lower bid at reserves sufficiently close to c₇.
Each permissible choice of a maximizing argument in (F) yields
such a buyer. This supplies the finite one-high buyer and selection
convention used in EXPOSURE and TERMINAL_GLOBAL.

Conversely, for the attained odds fixed, every normalized seller
has high score at most one from the finite-seller alternative.
Consequently any feasible seller variation retains that bound.
The high equality and this global inequality justify the
maximality premise used when differentiating frozen lower
certificates, once feasibility for that variation has been shown.
