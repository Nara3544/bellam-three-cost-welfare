# General inactive-prefix transfer: arbitrary live count m

**Lemma (sufficient parameter tests).** Fix $k\ge3$ seller costs in the adverse true-welfare tie model, normalized so $0=c_0<c_1<\cdots<c_{k-1}<1$. Suppose an attaining normalized pair has exactly the first $j_1\ge1$ positive ranks inactive, leaving $m=k-1-j_1\ge1$ live ranks. Let $K>0$ be the actual attained odds and $T_1\ge K$ an analytical cap. Let $g$ be a certified unrestricted $(k-1)$-cost welfare floor with $T_1/(1+T_1)<g$. Suppose a pointwise polynomial certificate $B(T_0,j_0)\le1$ exists on the aligned $(k-1)$-cost domain with $j_0=j_1-1$ inactive ranks and cap $T_0>T_1$. Set
$$d=T_0-T_1,\qquad e_1=\eta_{j_1}T_1-\eta_{j_0}T_0,\qquad e_2=\eta_{j_1}T_1^2-\eta_{j_0}T_0^2,\qquad \eta_j=\Bigl(\frac{j}{j+1}\Bigr)^{j+1}.$$
Then the $m$-live configuration at $k$ costs is **excluded** (strictly, when $T_1>K$) whenever either sufficient test holds:

| Test | Condition | Premise |
| --- | --- | --- |
| **A** (algebraic) | $e_1\ge0$ **and** $e_2\le d$ | None beyond certificate availability |
| **B** (activation) | $e_1<0$ (then $e_2<0$ automatically) | Physical activation $AU_i/m'>1/T_1$ at the live target |

The new-minus-old bracket at each aligned live rank $i$ is exactly
$$-d\Bigl(1+\frac{G_i}{D_i}\Bigr)+e_2\,\frac{wAU_i}{m'D_i}-e_1\,\frac{w}{D_i},$$
with $0\le wAU_i/(m'D_i)\le1$. Under Test A every term is nonpositive. Under Test B, $e_2=e_1T_1-\eta_{j_0}T_0d<0$ and activation gives $e_2\,AU_i/m'-e_1<e_2/T_1-e_1=-\eta_{j_0}T_0d/T_1<0$.

**This note derives the tests for arbitrary $(k,m)$, evaluates them exactly at $k=9$ for all $m$, and marks the unresolved domains explicitly. It proves no new exclusion by itself; it is a parameter-space map for the transfer method of [general-inactive-transfer](../../nine-lab/general-inactive-transfer/README.md) and [five-live-transfer](../../nine-lab/five-live-transfer/README.md).**

## 1. Parameterization by live count

At $k$ costs there are $k-1$ positive ranks. With $m$ live ranks the inactive count is $j_1=k-1-m$; the $(k-1)$-cost comparison certificate carries the same $m$ live ranks with $j_0=k-2-m=j_1-1$ inactive ranks. The framework requires $j_1\ge1$ (at least one inactive rank) and $j_0\ge1$ for the inherited majorant as stated; the edge case $j_0=0$ is treated separately in §4.

| Symbol | Meaning |
| --- | --- |
| $k$ | Total seller costs (including the zero cost) |
| $m$ | Live positive ranks at the high buyer, $1\le m\le k-1$ |
| $j_1=k-1-m$ | Inactive positive ranks at $k$ costs |
| $j_0=k-2-m$ | Inactive positive ranks at the $(k-1)$-cost comparison |
| $T_0$ | Analytical odds cap of the $(k-1)$-cost certificate |
| $T_1$ | Analytical odds cap at $k$ costs, $T_1<T_0$ |
| $g$ | Certified unrestricted $(k-1)$-cost welfare floor, $T_1/(1+T_1)<g$ |

## 2. Exact evaluation at $k=9$

Constants: $T_0=454362/100000$ (eight-cost certificate cap), $T_1=448146/100000$ (nine-cost witness cap), $g=204903/250000$ (unrestricted eight-cost floor), $U_9=817566823906909671/10^{18}$ (nine-cost witness ratio). Exact rational arithmetic confirms $U_9<T_1/(1+T_1)<g$ and $d=T_0-T_1=777/12500$.

| $m$ | $j_1$ | $j_0$ | $\operatorname{sgn}e_1$ | $e_2\le d$? | Test A | Test B | $j_0$ cube at 8 costs? | Verdict |
| ---: | ---: | ---: | :---: | :---: | :---: | :---: | :---: | --- |
| 1 | 7 | 6 | $-$ | yes | fail | **PASS** | yes | Excluded (Test B) |
| 2 | 6 | 5 | $+$ | yes | **PASS** | fail | yes | Excluded (Test A) |
| 3 | 5 | 4 | $+$ | yes | **PASS** | fail | yes | Excluded (Test A) |
| 4 | 4 | 3 | $+$ | yes | **PASS** | fail | yes | Excluded (Test A) |
| 5 | 3 | 2 | $+$ | **no** | fail | fail | yes (five-live) | Sign test fails; refined interval proof in [five-live-transfer](../../nine-lab/five-live-transfer/README.md) |
| 6 | 2 | 1 | $+$ | **no** | fail | fail | **no** (attaining-only) | **Unresolved** — see §3 |
| 7 | 1 | 0 | $+$ | **no** | fail | fail | **no** (fully active) | **Unresolved** — see §4 |
| 8 | 0 | $-1$ | — | — | — | — | — | $j_1=0$: no inactive rank, outside transfer scope |

Exact values of $d-e_2$ (positive means Test A's second condition holds):

| $m$ | $d-e_2$ (exact) | Sign |
| ---: | --- | :---: |
| 1 | $6172633209368392849689/34541896990720000000000$ | $+$ |
| 2 | $1592903335707417679/10673117280000000000$ | $+$ |
| 3 | $50513013085771/500000000000000$ | $+$ |
| 4 | $26494813036749/2000000000000000$ | $+$ |
| 5 | $-67390467911/384000000000$ | $-$ |
| 6 | $-7273811703/10000000000$ | $-$ |
| 7 | $-49587109329/10000000000$ | $-$ |

Exact values of $e_1$:

| $m$ | $e_1$ (exact) | Sign |
| ---: | --- | :---: |
| 1 | $-3165834308104017/690837939814400000$ | $-$ |
| 2 | $1071909858431/640387036800000$ | $+$ |
| 3 | $3234190943/270000000000$ | $+$ |
| 4 | $1234201887/40000000000$ | $+$ |
| 5 | $8260321/115200000$ | $+$ |
| 6 | $38387/200000$ | $+$ |
| 7 | $224073/200000$ | $+$ |

## 3. Unresolved domain: $m=6$ at $k=9$ (two inactive ranks)

Two independent obstructions:

1. **Sign test fails.** $e_1=38387/200000>0$ but $e_2=7895411703/10^{10}>d=777/12500$, so $d-e_2=-7273811703/10^{10}<0$. Neither Test A nor Test B applies. The bracket $-d(1+G_i/D_i)+e_2\,wAU_i/(m'D_i)-e_1\,w/D_i$ is not pointwise nonpositive on the old cube; a refined interval subdivision (as done for $m=5$ in five-live-transfer) would be needed.
2. **No predecessor cube.** The required $(k-1)=8$-cost certificate at $j_0=1$ inactive rank is an *attaining-seller-only* exclusion ([ONE_INACTIVE](../../eight-lab/ONE_INACTIVE.md) via [DEPENDENCY_MANIFEST](../../eight-lab/order-split-milestone/DEPENDENCY_MANIFEST.md)), not a pointwise polynomial cube $B(T_0,1)\le1$ on the full aligned domain. The transfer lemma requires the pointwise form. Even if the sign test passed, the certificate premise is absent.

## 4. Unresolved domain: $m=7$ at $k=9$ (one inactive rank)

Three independent obstructions:

1. **Sign test fails.** $e_1=224073/200000>0$ and $e_2=50208709329/10^{10}\gg d$, so $d-e_2=-49587109329/10^{10}<0$.
2. **Framework edge case $j_0=0$.** The inherited majorant of [general-inactive-transfer §1](../../nine-lab/general-inactive-transfer/README.md) is stated for $j_0\ge1$; at $j_0=0$ the low-cost AM–GM coefficient $\eta_0=0$ vanishes and the envelope structure changes. The bracket formula remains algebraically valid with $\eta_0=0$, but the predecessor certificate would need a fully-active eight-cost pointwise cube.
3. **No predecessor cube.** The eight-cost $j_0=0$ (fully active) case is resolved only by the off-diagonal reduction chain ([DEPENDENCY_MANIFEST §2, $j=0$ row](../../eight-lab/order-split-milestone/DEPENDENCY_MANIFEST.md)), which is an attaining-seller stationarity argument, not a pointwise polynomial certificate on aligned coordinates.

## 5. General $(k,m)$ sufficient-test summary

For arbitrary $k\ge3$ and $1\le m\le k-2$ (so $j_1=k-1-m\ge1$), the transfer excludes the $m$-live configuration at $k$ costs when **all** of the following hold:

1. **Cap gap:** $T_1/(1+T_1)<g_{k-1}$, where $g_{k-1}$ is the certified unrestricted $(k-1)$-cost floor and $T_1$ the $k$-cost analytical cap.
2. **Certificate availability:** a pointwise cube $B(T_0,j_0)\le1$ exists at $(k-1)$ costs with $j_0=k-2-m$ inactive ranks and cap $T_0>T_1$.
3. **Sign test:** either $e_1\ge0\land e_2\le d$ (Test A) or $e_1<0$ (Test B, requiring physical activation).

As $j\to\infty$, $\eta_j\to1/e$ from below. For large $j_0,j_1$ with $T_1<T_0$ one has $e_1\approx(T_1-T_0)/e<0$, so Test B becomes the generic regime; but certificate availability at $(k-1)$ costs is the binding constraint in practice, not the sign test.

## 6. Response to the sibling collapse result ([../MASS.md](../MASS.md))

The sibling note [MASS.md](../MASS.md) sharpens the fixed-live collapse floor of [general-inactive-collapse](../../../continuous/general-inactive-collapse/README.md) to the last inactive price, deriving at $k=9$:

| Live count $m$ | Inactive ranks | Sibling mass floor | Source |
| ---: | ---: | --- | --- |
| 7 | 1 | $\eta>1/56$ | [MASS.md](../MASS.md), $S=45436/10000$ (eight-cost) |
| 6 | 2 | $\eta>1/26$ | [MASS.md](../MASS.md), $S=4625/1000$ (seven-cost) |

where $\eta=1-Q$ is the conditional inactive mass. These are **mass floors, not count exclusions**: they exclude only sufficiently small conditional inactive mass at $m=6,7$, leaving larger masses open. The transfer axis (this note) fails to exclude the *count* at $m=6,7$ for two independent reasons each (sign test + missing predecessor cube, §3–4). The two methods are complementary and address different coordinates:

- **Transfer** (this note): excludes entire live *counts* when a pointwise predecessor cube exists and the sign test passes. At $k=9$ this covers $m\le4$ directly and $m=5$ via the refined five-live interval proof. It cannot reach $m=6,7$.
- **Collapse** ([MASS.md](../MASS.md)): excludes small inactive *masses* at any live count when a shorter-support unrestricted odds lower $S>T$ exists. At $k=9$ this gives $\eta>1/56$ ($m=7$) and $\eta>1/26$ ($m=6$).

**Neither method resolves $m=6$ or $m=7$ at $k=9$.** The remaining open domain is: $m=6$ with $\eta>1/26$, and $m=7$ with $\eta>1/56$, together with the fully active case $m=8$ (outside both methods' scope). The floors combine by maximum with the earlier $\eta>1/148$ from [FIXED_LIVE_COLLAPSE §6](../../../continuous/general-inactive-collapse/FIXED_LIVE_COLLAPSE.md), never by addition. The sibling script [verify_mass.py](../verify_mass.py) replays independently (`PASS 7 56`, `PASS 6 26`).

## 7. Reproduction

```sh
python3 -B verify_general_transfer.py
```

The script uses only `fractions.Fraction` exact rational arithmetic. It checks: (a) the cap-gap chain $U_9<T_1/(1+T_1)<g$; (b) all $\eta_j$ values; (c) the signs of $e_1$, $e_2$, $d-e_2$ for every $m$ at $k=9$; (d) the bracket nonpositivity under Test A and Test B on sampled aligned coordinates; (e) the certificate-availability matrix against the pinned eight-cost manifest.
