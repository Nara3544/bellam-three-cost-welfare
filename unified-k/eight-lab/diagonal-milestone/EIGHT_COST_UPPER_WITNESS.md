
# Eight-cost witness: independent exact primal upper replay

Pinned source commit **2eb60a66b872752597c88eed0e6121cc153bbf7a** of Nara3544/bellam-three-cost-welfare:
- [verify_witnesses_k8_9_10.py](https://github.com/Nara3544/bellam-three-cost-welfare/blob/2eb60a66b872752597c88eed0e6121cc153bbf7a/unified-k/breaker/verify_witnesses_k8_9_10.py), source blob f851c716e11d00ea24618cef9d7a261b4a7adc80.
- [witnesses_k8_9_10.json](https://github.com/Nara3544/bellam-three-cost-welfare/blob/2eb60a66b872752597c88eed0e6121cc153bbf7a/unified-k/breaker/witnesses_k8_9_10.json), data blob 1e62acd6a9ee959344771f0b655e5c2658e5a371.
- [canonical_k.py](https://github.com/Nara3544/bellam-three-cost-welfare/blob/2eb60a66b872752597c88eed0e6121cc153bbf7a/unified-k/breaker/canonical_k.py), engine blob 8d16928c57221d26c2a9adc1bb1c36aeef2fe690.

Eight-cost input uses hazards (4760681,5984306,6920037,7606151,8134557,8576518,8980633)/10^8 and common positive-profit factor x=91667995/10^8. Replay the pinned driver with Python 3.12, assertions enabled, from unified-k/breaker. My replay independently ran the k=8 branch of the pinned code with all checks unchanged, loading the pinned engine/text in memory; no other k branch result is reported.

Output: 65 buyer atoms, 67 critical reserve cut points and 134 exact rational probes, best reserve 0, canonical score [1,1]. The primal check uses all endpoints and intervening reserve regimes (plus tail), verifies the same actual odds and welfare as the literal threshold-tree sum, and tests the strict upper at every probe. This is a rational **feasible witness**, not a claim that its rounded parameters are stationary or optimal. Its actual ratio lies in the exact interval

    [819612280863820575/10^18, 819612280863820576/10^18)
and its exact odds lie in [45436146362329341/10^16,45436146362329342/10^16).

Hence \(\gamma_8<819612280863820576/10^{18}\) under the adverse model. Combined **only after** the independent lower composition at the same model and \(k=8\), the enclosure is

    204903/250000 <= gamma_8 < 819612280863820576/10^18.
 
The exact raw ratio interval width is \(8776994393/31250000000000000\), approximately \(0.0000280864\) **percentage points**. The strict upper and non-strict lower are different numbers. The local algebraic stationary analysis is not an ingredient in this upper-bound argument and does not identify the exact unrestricted value. The precise upper comparison odds, \(25612883776994393/5637116223005607\), also lie strictly below the independently used inactive-case diagnostic cap \(454362/100000\).
