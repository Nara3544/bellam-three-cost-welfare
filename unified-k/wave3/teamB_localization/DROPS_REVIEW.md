# Independent review of EFFECTIVE_DROPS, cutoff 10²⁹+1

**Verdict.** No blocking error found, conditional on the cited upstream results.
I checked the new threshold, (2a), and §4 after the earlier read-only
review of the block comparison. This is not independent certification
of SHORT_STARTUP, EFFECTIVE_STARTUP or EFFECTIVE_CONTACT.

* With e=10⁻¹¹, 29·14/10²⁹ < e²/4. EFFECTIVE_STARTUP §6 gives
  a_i < e/2, hence β_i=a_i/(1−a_i)<e. The opening bounds follow
  from the odds range and ordered contact as summarized at the end.
  RATE §1 uses buyer probability units, so its high mass is 1/(1+B).
* Between atoms R′=−F(P′+R)/E. Substitution gives the displayed
  derivative of Z. The seller and buyer jumps are additive, even
  at ties. Multiplication by the child denominator cancels one
  factor of E in (1). Only the next cell can contribute an extra
  endpoint buyer, with debit at most 960e V².
* In (2a), the drift coefficient is at least B/8 ≥ 1/48.
  The cell error uses (E(c_r)−E)/(1−c_r) ≤ 6e and the reciprocal
  difference ≤36e, times 2gwF ≤ 4F. Integration gives ≤168e V.
  The derivative error divided by e V² is at most
  6[37·200+2(80·80+240)] = 124080. Adding 13440 and 960 still
  leaves ample room under 300000.
* Both motions preserve internal ordering and the strict boundary
  gap for small t. CONTACT (3) applies with a common pad strictly
  between both tops (and all lows) and one. The rightward motion
  makes the CDF difference negative, hence the left lower bound
  in (5). The other motion gives the right upper bound.
* Dividing by the expectation of E(c_r)² changes only the right
  marginal in the normalized lower bound. Convexity gives
  E(c_i)/E(c_r) ≤ c_i/c_r. Ordering yields
  c_r−c_i ≥ (1−c_r)(F_r−F_i)/F_i ≥ (F_r−F_i)/6.
  The left covariance is nonnegative and the right density ratio
  is at least 1/6. The endpoint bias bound holds even for a
  singleton block. The final strict inequality has slack greater
  than 5·10⁻⁶ after subtracting the upper bound.

Replay with python3 -B verify_effective_drops.py returned
PASS budgets, 100 differential identities and 16 ordered trees.
