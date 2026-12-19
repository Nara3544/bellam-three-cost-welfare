# Two-sided first-price condition and a relative profit gap

Under RECORD_PRICE's hypotheses put g=1−max_{i>1}Y_i/Y₁.
Then g<9/50. Suppose g>0, and retain RECORD_PRICE notation.

## Interior arguments

Let U=c+(1−c)g. Then c<U<c₂ since the maximum includes Y₂.
Bidding U beats or ties every later cost bid at the high buyer
and therefore also at smaller parents with a positive later
gain. Hence every suffix edge has cutoff ≥U. Its selected
score is at least K−δ/(R+g), by testing U and discarding all
children. This strictly exceeds n(c)=K−δ/R. In particular
every selected suffix value exceeds c, even on a flat envelope.

Finiteness now lets us raise c slightly while keeping all suffix
arguments fixed. The strict first record persists. At each fixed
argument as reserve, the acceptance of all eligible bids is
unchanged. The positive first leaves still follow their cutoffs,
and discarded edges can still be ignored. Thus the derivative
in RECORD_PRICE vanishes, giving the equality

    K(1+u)e_J = 2RT/Q + R Σ_J w n₁.

Here T=C(1+H)/Q. The leaf contribution in RECORD_MASS is
u(K e_J/R−T/Q). Substituting the equality, using n₁≤K(1−b),
and using the improved suffix score above in radial stationarity
T−H=Σ w(K−n_v), we obtain

    T ≤ (1+u)H + K [u(1−b)+(1+u)b/(1+g/R)] Hs.

Since C/Q−1−u>0 and H≥Hs, it follows that

    C/(Q Hs)+C/Q−1−u ≤ K [u(1−b)+(1+u)b/(1+g/R)].           (1)

## Exact check

Run python3 -B verify_record_gap.py: PASS 32129. Use the same
bounds and 18 refinement passes as verify_price.py, now on
the surviving box of RECORD_PRICE and RECORD_MASS. For g≥9/50
replace the upper bound on a by top=(1−9/50)t since each
y_i≤1−g. This adds at least (9/50)t to the lower bound for
δ=B−1−R−a, also used in b=δ/(KR). The Cauchy estimate on
Hs still uses the full hazard bound t.

For the additional gain test, the suffix-only modified score
from RECORD_CAP is ≤1+p at a first-level child, where p is
the sum of preceding suffix hazards. Thus its root sum is at
most (1−g)(t+t²/2) by summing a_i y_i(1+p). For retained
first leaves the contribution after subtracting (δ/K) times
their weight is at most u e(1−b), since Z≤R. This proves

    B/K+(δ/K)Hs ≤ (1−g)(t+t²/2)+u e(1−b).

Finally apply (1) with Hupper bounding Hs above. The code
skips this test if its lower bound on C/Q−1−u is nonpositive.
All other comparisons are inherited from verify_price.py.
