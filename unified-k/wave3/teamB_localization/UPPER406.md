# Excluding S ≥ 54 up to odds 4.06

Under the one-high and canonical high equality hypotheses
of EFFECTIVE_STARTUP §1, assume K≤203/50. S54 applies with
this larger cap. This result is separate from the projected
dual and the startup tests, which have their own ranges.

For S≥1200, continuous/oneparam-790/PROOF §2 gives

    J(S) ≤ (1+log(1+K)) √(2KS) < 2.7 √(2KS) < S/K.

The fifth Taylor partial sum at 1.7 exceeds 5.06 and
2·2.7²·4.06³<1200. This replaces the sufficient 18K³
threshold in the original verifier.

For 54≤S≤1200 use the same primitive and tangent bound
with budget U+4.06 and target 1+L/4.06 on [L,U]. Insert
a new right endpoint 54.4 after 54.24766. Copy the first
mesh, dilating distances from 1 and flooring in units of
10⁻¹². Split the next four records into eight intervals
each, truncating their meshes at each new right endpoint
and giving a truncated cell zero weight. Reference values,
cell weights and multipliers are only trial data. Recompute
every profit floor by integer bisection on [0,U−t], keeping
only passing candidates (zero is allowed). The final verify
call checks the entire list afresh, including mesh endpoints,
monotonicity, cumulative weights, all root inequalities and
strict margins. The bisection need not maximize the floor.

Run python3 -B verify_upper406.py. The replay verifies 46
intervals, 14783 cells, with minimum strict margin at least
625076085/10¹². No unrestricted source or data is modified.
