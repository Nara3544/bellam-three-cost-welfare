# Retain the initial gap in the cell price

Within the setup of INITIAL_RATIO and STARTUP take a cell whose
upper coordinate top is strictly below x₀. Its lower coordinate
is at least a, rounded down. At every interior point s of this
cell the posting profit is q−s, so

    p−g(1+s)=q−s≤P−a,

where P is the upper p endpoint. Thus in the second cell bound
one may use the linear debit g m₀/(P−a) instead of g m₀/P.
Here m₀ is the fixed nonnegative coefficient of STARTUP.
The gain-side slope after the two INITIAL_RATIO subtractions
is unchanged. If the combined slope is negative, replace it by
zero. Otherwise multiply by the same upper bound on the
weighted mean of g. The first cell estimate via joint concavity
is unchanged. Take the minimum of the two estimates as before.
Skip the strengthening if a≥P. For numerical safety the
implementation also skips it if P−a is below one tenth of P.

This is a local improvement and supplies no new activation
threshold on its own.

Run python3 -B verify_initial_cell.py. The 810 rational
regression cases exercise the coefficient and cap arithmetic,
including both sides of the denominator guard and equality at
the initial cutoff. The test is independent of the long replay.
