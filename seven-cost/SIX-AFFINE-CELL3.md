# Exact six-dimensional Bregman exterior certificate, cell 3

On 2026-12-16 15:27 UTC the source `six_bregman_modular_extended_candidate.cpp` passed the complete named exterior hazard slab **cell 3**. The saved source SHA-256 with one terminal LF is `adfecc2729113b68f11ca1e83ceb6dade71b19cdbd4cc9c0fdbde28045286559` (the matching execution copy had one extra trailing newline only, SHA-256 `fdd732f7aee306fe27dfdd5f0d9a9c6f88ad7ff37df149ed55daed5a91c4c3a5`). The source difference and selector were independently audited. It is the independently audited fixed-trial affine producer with an explicit first-exit hazard selector and a higher resource cap; neither mathematical bounds nor arithmetic were altered.

```sh
g++ -std=c++20 -O3 -march=native six_bregman_modular_extended_candidate.cpp -o outer_modular_six200
./outer_modular_six200 3
```

Reference output, exit status 0:

```
PASS calls=18888583 depth=36 inner=0 positive=9444292 checks=18778975 errors=3
```

The full box is the floor-rounded 2^-40 enclosure of 1/125 ≤ each hazard ≤ 1/4, with 10/256 ≤ a1 ≤ 22/256 and 26/256 ≤ a2 ≤ 1/4. Other hazards remain at their full bounds. The exact sum gateways use the independently justified strict 3/8 < A < 3/4. For each such vector, the verified Bregman positivity applies to all physical ordered z, not just to a particular matched switch or ratio. At each leaf the trial is re-enclosed with the same dyadic hazards, and the exact nonlinear scalar penalty is upper-bounded analytically; selecting a stationary-looking trial does not assume stationarity. Both branches of every split must succeed. Three conservative arithmetic exceptions were subdivided, and no contact box was deferred. Since this slab deliberately includes overlap at a2=26/256, it closes the complete corresponding 7D exterior slab at every original switch.

The four stronger historical 7D switch band passes are not needed for this proof. See `SIX-AFFINE-AUDIT.md` and `log_bregman.md` for base verification and the exact curvature proof. This result does not cover exterior cell 0.
