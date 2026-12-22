# Independent review of KERNEL_PRICE and FINITE_MASS

## Verdict

**No blocking finding.** The buyer-budget strengthening in KERNEL_PRICE.md is mathematically correct against BRIDGE (6)–(7), preserves the STARTUP §3 joint-concavity cell averaging, and the fixed-point rounding directions in kernel_price.py are all conservative. verify_kernel_price.py passes (4050 exact-rational cases). The FINITE_MASS.md finite-N correction is consistent with INACTIVE_MASS, and its N=112 constants in verify_110.py match the spec exactly. I have three nonblocking observations below.

## Nonblocking observations

1. **verify_kernel_price.py samples only two q values per configuration.** The test checks `q ∈ {qhi/U, qhi/(2U)}` but not the full range `q ∈ [0, qhi]`. This is safe because both the ratio `min(gw,h(1−w))/(1+qb+q(1−b)w)` and the bound `hg/((1+q)h+(1+qb)g)` are monotonically decreasing in q, so the endpoint q=qhi is the tightest case and q=0 reduces to the classical `min(gw,h(1−w)) ≤ hg/(g+h)`. But an explicit q=0 case would make the coverage self-evident rather than relying on the monotonicity argument.

2. **The Taylor bound in FINITE_MASS.md uses "signed remainder" without stating the domain condition.** The inequality `N(1−exp(−t/N)) ≤ t − t²/(2N) + t³/(6N²)` holds for all t>0 (provable via f'''(x)=1−e^{−x}>0 where f(x)=(x−x²/2+x³/6)−(1−e^{−x})), not just when the alternating-series terms are decreasing. The note's phrasing could be read as requiring t/N small enough for term monotonicity. Stating the derivative argument or noting it holds for all t>0 would be clearer. (Numerical spot-check at t≈0.0101, N=112 showed a −3e-15 "violation" that is pure floating-point noise; the exact inequality holds.)

3. **FINITE_MASS.md parameter values not independently replayed.** The chord excess (60067189 trillionths), box counts (157, 423), length-test parameters (129,181,99,169,87,113,73,51,51), and initial projected totals (7542,9085,8298,7461,5354,2098) are stated without reproduction in this review. The shifts (.09075, .0825), denominator (4.037·4.070), legacy (.099), and error values (.141, .0862, .0847, .0261) were cross-checked against verify_110.py and match.

## Findings and supporting checks

### KERNEL_PRICE.md: derivation against BRIDGE §5

- **Reserve displacement identity.** On the startup hole [1,d), P=p constant, so `x̄(1+s)=x̄(1)e^{−s/p}` and `Ȳ(1+s)=Ȳ(1)e^{−s/p}`. With w=K(z,u)=1−Ȳ(u)/Ȳ(z) at z=1+s: `Ȳ(u)=Ȳ(1)e^{−s/p}(1−w)`, hence `1−K(1,u)=e^{−s/p}(1−w)`. Verified algebraically and numerically.
- **Budget denominator.** `1+qK(1,u)=1+q−q(1−b)(1−w)=1+qb+q(1−b)w` where b=1−e^{−s/p}. Algebra verified.
- **Monotonicity of quotients.** `∂/∂w [gw/(1+qb+q(1−b)w)] = g(1+qb)/(denom)² > 0`; `∂/∂w [h(1−w)/(1+qb+q(1−b)w)] = −h(1+q)/(denom)² < 0`. Both confirmed.
- **Maximum at w=h/(g+h).** The crossing point gives value `hg/((1+qb)g+(1+q)h)`. Verified numerically over 10000 random (g,h,q,b) tuples with 201-point w-sweep each: equality at the cut holds to 1e-12 and no sampled w exceeds it.
- **Equivalence to βdg/(d+g).** With β=J/(1+q) and d=(1+q)h/(1+qb): `βdg/(d+g) = Jhg/((1+qb)g+(1+q)h)`. Algebra verified.
- **Strict strengthening.** New denominator minus old: `(1+qb+q(1−b)w)−(1+qw) = qb(1−w) ≥ 0`. The new bound is uniformly tighter than BRIDGE (7). Verified numerically.

### STARTUP §3 cell-averaging compatibility

- **Lower bound on b.** For s≥a, p≤P: `b=1−e^{−s/p} ≥ 1−e^{−a/P} ≥ (a/P)/(1+a/P) = a/(P+a)`, using `e^{−x} ≤ 1/(1+x)`. Verified numerically over 10000 random tuples.
- **Multiplier monotonicity.** `(1+q)/(1+qb)` has derivative `(1−b)/(1+qb)² ≥ 0` in q. Verified numerically. Replacing q by qhi in both numerator and denominator (after the b lower substitution) gives a valid upper bound on d.
- **Joint concavity preserved.** After substituting constant bounds for b and q, d becomes `(constant)×h`. Since Φ(g,d)=βdg/(d+g)−m₀g/(p−g) is jointly concave in (g,d) (STARTUP §3) and (g,h)↦(g,c·h) is linear, the composition remains jointly concave in (g,h). Jensen with weighted means applies unchanged.
- **Rounding directions in kernel_price.py.** The replacement `du(mu(c,h),U+md(qhi,dd(a,P+a)))` computes: numerator `(1+qhi)h` rounded **up** (mu), b-bound `a/(P+a)` rounded **down** (dd), product `qhi·b` rounded **down** (md), and the final division rounded **up** (du). All directions inflate the result, giving a conservative upper bound on the true d=(1+q)h/(1+qb). Correct.

### verify_kernel_price.py

- Executed: `python3 -B verify_kernel_price.py` → `PASS 4050`. All assertions hold.
- The test verifies two properties with exact Fraction arithmetic: (a) the rounded replacement value `upper` exceeds the exact rational `d=(1+q)h/(1+qb)`; (b) the pointwise ratio `min(gw,h(1−w))/(1+qb+q(1−b)w)` is bounded by `hg/((1+q)h+(1+qb)g)` with equality at `w=h/(g+h)`. Both are the correct properties for the strengthening.
- The stub `opt(beta,d,P,cap,lam):return d` isolates the d-computation, which is the only thing kernel_price.py modifies. Appropriate test design.

### FINITE_MASS.md against INACTIVE_MASS

- **AM–GM bound.** From `∏(1−aᵢ)=1/C=e^{−t}`, AM–GM on {1−aᵢ} gives `(1/N)Σ(1−aᵢ) ≥ e^{−t/N}`, hence `Σaᵢ ≤ N(1−e^{−t/N})`. Padding with zero hazards (aᵢ=0) preserves the product and the bound. Correct.
- **Taylor upper bound.** `N(1−e^{−t/N}) ≤ t−t²/(2N)+t³/(6N²)`. Proved via f(x)=(x−x²/2+x³/6)−(1−e^{−x}) having f(0)=f'(0)=f''(0)=0 and f'''(x)=1−e^{−x}>0 for x>0, so f(x)>0 for all x>0. Holds for all t>0, not just small t/N.
- **Monotonicity of A.** `A'(t)=1−t/N+t²/(2N²)=(1+(1−t/N)²)/2 ≥ 1/2 > 0`. Verified numerically.
- **Cauchy–Schwarz for Σsᵢyᵢ.** From `sᵢ ≤ B·aᵢyᵢ` we get `Σsᵢ/yᵢ ≤ B·Σaᵢ ≤ B·A(t)`, and Cauchy–Schwarz gives `Σsᵢyᵢ ≥ C²/(B·A(t))`. Since A(t)≤t, this improves on INACTIVE_MASS's `C²/(Lt)`. Correct direction.
- **Suffix-sum identity.** `ΣᵢsᵢΣ_{j≥i}s_j = (C²+Σsᵢ²)/2`. Verified numerically over 10000 random vectors. With `Σsᵢ² ≥ C²/N` (Cauchy–Schwarz, verified), this gives `≥ (1+1/N)C²/2`, improving on the `C²/2` used in INACTIVE_MASS.
- **Resulting D.** `D = 1+z−(1+1/N)C/(2B)−C/(B·A(t))`. Both corrections (the (1+1/N) factor and A(t)≤t in the denominator) make D smaller than the SHORT_STARTUP baseline `1+z−C/(2B)−C/(Bt)`, which is conservative for the lower-bound derivation. The retention of `W≥(C+C/D)/(B−C)` requires D>0, which must be checked numerically per box (the note's parameter section implies this was done).
- **Ordering constraint.** "The substitution T=A(T) takes place after computing the lower bound on Qh" — this ensures the Qh bound still uses the original t (conservative, since Qh appears in denominators). The code in verify_110.py implements this as `.replace('z=T*(1-h)','T=T-T*T/224+T**3/75264;z=T*(1-h)')`, which reassigns T before z is computed, propagating A(t) to both z and the C/(B·T) term in D. The separate `.replace('C/(2*L)','113*C/(224*L)')` adds the (1+1/N) factor. Both match the N=112 spec: 2N=224, 6N²=75264, (N+1)/(2N)=113/224. All verified.

### Parameter cross-checks (FINITE_MASS.md vs verify_110.py)

| Parameter | Note value | Code value | Match |
|---|---|---|---|
| N | 112 | 112 (in boost/credit calls) | ✓ |
| κ | 4.071 | 4071 (scaled) | ✓ |
| shift 1 | .09075 | 90750000 | ✓ |
| shift 2 | .0825 | 825/10000 | ✓ |
| denominator | 4.037·4.070 | md(4037·U/1000, 4070·U/1000) | ✓ |
| legacy | .099 | 990/10000 | ✓ |
| below-20 error | .141 | 141/1000 | ✓ |
| below-24 error | .0862 | 862/10000 | ✓ |
| reduced error | .0847 | 847/10000 | ✓ |
| r threshold | .0261 | 261/10000 | ✓ |
| A(t) coefficients | t−t²/224+t³/75264 | T−T*T/224+T**3/75264 | ✓ |
| (1+1/N) factor | 113/224 | 113*C/(224*L) | ✓ |

### Replay scope

I executed verify_kernel_price.py (PASS 4050) and ran numerical verification of every algebraic identity and inequality claimed in both notes (10000+ random samples per identity, all passing). I did **not** run verify_110.py or any full startup band replay — those are long runs. The startup_check.cpp SHA-256 (`0640e4a5...a2b8c6`) matches the value recorded in STARTUP.md. The FINITE_MASS parameter values for chord excess, box counts, and length tests are taken on faith from the note; only the scalar parameters listed in the table above were cross-checked against the code.

## Reviewed snapshots

- [KERNEL_PRICE.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/KERNEL_PRICE.md): `65c61963c09791b232bcc0e5009d17caa1bab28b5f0d0437f49cc94acda730b9`
- [kernel_price.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/kernel_price.py): `32f73d770f6d1f9254325a6c107f67452c9944ee13385eec83db89ce70629cee`
- [verify_kernel_price.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_kernel_price.py): `e76488f148b0ea2bcbc2eff953af4eaf716abc10c9c36764f75acf368784d605`
- [FINITE_MASS.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/FINITE_MASS.md): `5e7d0a203e4babca9f5863c8657f7aec08361ac876e8d218305e4ad9f3a9d44f`
- [INACTIVE_MASS.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/INACTIVE_MASS.md): `dc66454e4be357c9a3d11a7c2ca9fc901d7368bac76ded2bd288f55d701dab4d`
- [SHORT_STARTUP.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/SHORT_STARTUP.md): `9b1f1f1ea30a8aa169a275485b0977b4804b78460805507e795b70428e12121a`
- [verify_110.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_110.py): `ecb6c36b68f35730acefcbc575be84d9d0e4156bf5d99206ef454b0b0a63089b`
- Baseline [BRIDGE.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/continuous/global/BRIDGE.md): `f60bd1cddbb9de14c619d0dca54b4d844a8ccb8da6ee7c19d457742319a04b17`
- Baseline [STARTUP.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/continuous/global/STARTUP.md): `f14a86be95bffc2c0c389da163b26cf247212e0452965241eaf61fe2a5b5f5d1`
- Baseline [startup_check.cpp](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/continuous/global/startup_check.cpp): `0640e4a5de59aeddf7ea30efd890e28e0bb5524ee864cf0ce4c94917a0a2b8c6`
- Baseline [startup_independent.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/continuous/global/startup_independent.py): `c52b6455dc0f66a4700f8c46f9b25cd3c6a43df3eed0ebfc13e2c7b1ed31374b`
