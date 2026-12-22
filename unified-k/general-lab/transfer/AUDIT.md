# Audit: general inactive-prefix transfer parameter map

## Scope

This note maps the sufficient parameter tests of the inactive-prefix transfer method over arbitrary live count $m$ at arbitrary $k$, with exact evaluation at $k=9$. It **derives no new exclusion**. It systematizes the sign conditions already proved in [general-inactive-transfer](../../nine-lab/general-inactive-transfer/README.md) §2 and identifies precisely where they fail.

## What is checked and how

All checks use exact `fractions.Fraction` arithmetic in [verify_general_transfer.py](verify_general_transfer.py). Run `python3 -B verify_general_transfer.py` (no `-O`).

1. **Cap-gap chain.** $U_9=817566823906909671/10^{18}<T_1/(1+T_1)<g=204903/250000$ with $T_1=448146/100000$. Also $d=T_0-T_1=777/12500$ with $T_0=454362/100000$.
2. **$\eta_j$ table.** $\eta_j=(j/(j+1))^{j+1}$ for $j=0,\dots,8$; monotone increasing, $\eta_0=0$, all $<2/5$.
3. **Sign table at $k=9$.** For each $m=1,\dots,7$: exact $e_1$, $e_2$, $d-e_2$ as reduced fractions; Test A ($e_1\ge0\land e_2\le d$) and Test B ($e_1<0$) evaluated; cross-checked against the certificate-availability matrix pinned to the [eight-cost DEPENDENCY_MANIFEST](../../eight-lab/order-split-milestone/DEPENDENCY_MANIFEST.md).
4. **Bracket sampling.** On $300$ random aligned coordinate tuples per $m\in\{1,\dots,7\}$ (hazards $a_i\in(0,1)$, first profit $1-s$, ratios in $(0,1]$, $h=w/s\in(0,1)$), the bracket $-d(1+G_i/D_i)+e_2\,wAU_i/(m'D_i)-e_1\,w/D_i$ is verified $\le0$ on every sample where Test A or activated Test B applies ($2700$ Test-A samples, $267$ Test-B samples). Where both tests fail, $1538$ positive-bracket samples confirm the sign test is not vacuously satisfied — the bracket genuinely can be positive, so failure of the sufficient test is informative, not an artifact.
5. **Certificate matrix.** $j_0\in\{3,4,5,6\}$: pointwise cubes exist (MAP_R5). $j_0=2$: five-live cube exists (HALVES/MAP_R5). $j_0=1$: attaining-seller-only (ONE_INACTIVE), no pointwise cube. $j_0=0$: fully active off-diagonal reduction only, no pointwise cube.

## Results at $k=9$

| $m$ | Verdict | Reason |
| ---: | --- | --- |
| 1 | Excluded | Test B ($e_1<0$), cube at $j_0=6$ |
| 2 | Excluded | Test A, cube at $j_0=5$ |
| 3 | Excluded | Test A, cube at $j_0=4$ |
| 4 | Excluded | Test A, cube at $j_0=3$ |
| 5 | Sign test fails | $d-e_2<0$; cube at $j_0=2$ exists; resolved separately by [five-live-transfer](../../nine-lab/five-live-transfer/README.md) interval proof |
| 6 | **Unresolved** | $d-e_2=-7273811703/10^{10}<0$ **and** no pointwise cube at $j_0=1$ |
| 7 | **Unresolved** | $d-e_2=-49587109329/10^{10}<0$ **and** $j_0=0$ edge case **and** no pointwise cube |
| 8 | Out of scope | $j_1=0$: no inactive rank |

## Explicit unresolved domains

- **$m=6$, $k=9$** (two inactive ranks): sign test fails; predecessor $j_0=1$ certificate is attaining-seller-only. A refined interval subdivision on a hypothetical $j_0=1$ cube would be needed, but no such cube exists.
- **$m=7$, $k=9$** (one inactive rank): sign test fails; $j_0=0$ is outside the $j_0\ge1$ framework; no fully-active pointwise cube at eight costs.
- **Sibling mass floors** ([../MASS.md](../MASS.md)): $\eta>1/56$ at $m=7$, $\eta>1/26$ at $m=6$. These constrain mass, not count. The remaining open region is $m=6$ with $\eta>1/26$ and $m=7$ with $\eta>1/56$.

## Dependencies (pinned, not re-proved here)

- [general-inactive-transfer](../../nine-lab/general-inactive-transfer/README.md) §§1–2: aligned coordinate model, bracket formula, Test A/B derivation.
- [five-live-transfer](../../nine-lab/five-live-transfer/README.md): refined interval proof for $m=5$ where the sign test fails but a cube exists.
- [eight-cost DEPENDENCY_MANIFEST](../../eight-lab/order-split-milestone/DEPENDENCY_MANIFEST.md): certificate availability by $j_0$.
- [FIXED_LIVE_COLLAPSE](../../../continuous/general-inactive-collapse/FIXED_LIVE_COLLAPSE.md) and [../MASS.md](../MASS.md): complementary mass-floor method.
- Exact constants $T_0,T_1,g,U_9$ from [breaker/verify_witnesses_k8_9_10.py](../../breaker/verify_witnesses_k8_9_10.py) and the [unrestricted eight-cost proof](../../eight-lab/order-split-witness-cap/README.md).

## What this audit does not claim

- No new exclusion at $m=6$ or $m=7$.
- No replay of the eight-cost cubes or the five-live interval certificate.
- No claim that the bracket sampling in check 4 covers the full aligned domain; it is a regression on sampled coordinates, not a proof. The analytic derivation of Test A/B is in [general-inactive-transfer](../../nine-lab/general-inactive-transfer/README.md) §2.
