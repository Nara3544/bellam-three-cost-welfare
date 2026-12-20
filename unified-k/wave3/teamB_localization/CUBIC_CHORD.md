# Reuse the interior tangent window at 164 and 165 costs

Use CHORD_WITNESS with m=163, x=.93565. Choose hazards
a_i = f((2i+1)/m−1)/m for 0≤i<m, with

    f(t)=.5695+.1894t−.0996(t²−1/3)+.054(t³−3t/5).

These are trial parameters. The directed replay checks the
survival sequence, activation and chord monotonicity individually.
As in CHORD_WITNESS the actual hazards are recovered from
successive rounded survival products. The proof needs no
optimality assertion for f.

Run python3 -B verify_cubic_chord.py. At the same lower FAMILY
odds plus .022 as in INTERIOR_TANGENT, the score exceeds one
by at least 27808883 trillionths. By diagonal benchmark decrease,
the odds bound therefore applies from k=164. All remaining
INTERIOR_TANGENT checks use an upper count of 172, so their
full nine-band replay applies unchanged at 164 and 165 as well.
This extension is conditional on the same prior results.
