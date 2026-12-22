# Nine-cost first-drop cover with inv8 and cap 448146/100000

## Result and scope

[verify_order_split_witness_cap_inv8.cpp](verify_order_split_witness_cap_inv8.cpp) is the nine-cost variant of `unified-k/eight-lab/order-split-witness-cap/verify_order_split_witness_cap.cpp`. It uses at most eight positive hazards and the outward upper endpoint of
\[
 K_+=\frac{448146}{100000}=\frac{224073}{50000}=4.48146.
\]
All 30 closed slices passed in the sequential one-core run recorded below. The source SHA-256 is
`5e7db4e738974a8e50b84cfbf9eb00785afebbeac5b9398afa586457c1d5aa3f`.

This is a directed-interval cover of the scalar necessary conditions for a **first strict profit drop** in an attaining, fully active, ordered seller. It is conditional on the inherited ORDER_ROWS/ORDER_SPLIT, FIRST_GLOBAL, TOP_FLOOR, SPLIT_JOINT, FULL_ORDER, attainment, and activation arguments. It is not a sharp value or a complete unrestricted nine-cost proof.

## Exact cap and box premises

Let $K_{\mathrm w,9}=44814591370690667/10^{16}$, let $U_9^{\rm old}=817566823906909671/10^{18}$, and let $U_9^{\rm new}$ be the pinned improved feasible witness ratio in [../drop/replay.py](../drop/replay.py). Exact rational checks give

* $U_9^{\rm new}/(1-U_9^{\rm new})<K_{\mathrm w,9}<K_+<568/125<91/20$;
* $K_+-K_{\mathrm w,9}=8629309333/10^{16}$ and $454362/100000-K_+=777/12500$;
* $K_+/(1+K_+)=224073/274073$, with both $U_9^{\rm old}$ and $U_9^{\rm new}$ below this transform, and $K_+/(1+K_+)<204903/250000$;
* $1/(1+K_+)=50000/274073>1/8$.

Thus the feasible witness, together with the inherited strict decrease of $\gamma_k$ when extending beyond nine costs, puts the actual odds strictly below the initializer. At nine costs the actual attaining odds are not computed here; this is **cap-conditional**, not an actual-odds identification.

The 30 slices still cover $A\in[1/8,2]$ in width $1/16$, with $r\in[0,4]$, $u\in[0,1]$, and $H\in[0,128]$. The inherited actual box $A\in(1/8,9/5)$, $r\in(0,4)$, $u\in[0,1)$, $H<128$ remains valid because $K_+<91/20$; no narrower unproved box is substituted. The chamber constants remain $.03(1+r)<P<.17(1+r)$ and $h\le3/20$: FIRST_GLOBAL, TOP_FLOOR, and FULL_ORDER state $k\ge8$, and SPLIT_JOINT's $(4.55,m=8)$ regime explicitly covers $k=8,9$. The loop counts in the C++ are refinement or slice counts, not seller-hazard counts.

## Rigorous inv8 water filling

Write $q=\prod_i(1-a_i)$ and $A=\sum_i a_i$, with $m\le8$ positive hazards and zeroes appended. For a box lower endpoint $A_0$ and one or two coordinate floors, put $U=\max(u_0,b_0)$ and $B=\min(u_0,b_0)$ (with $B=0$ when absent). Minimize $1/q$, equivalently $\sum_i-\log(1-a_i)$, over eight coordinates in $[0,1)$ with sum at least $A_0$ and the stated floors.

Every factor is nondecreasing, so the minimum uses total $\max(A_0,U+B)$. At fixed total, pairwise averaging and convexity of $-\log(1-a)$ show that the minimizer is the clipped common water level:

1. If $U\le A_0/8$, all eight coordinates are $A_0/8$.
2. Otherwise pin $U$ and set $t_1=\max(A_0-U,0)/7$. If $B\le t_1$, the vector is $[U,t_1,\ldots,t_1]$ with seven $t_1$ entries.
3. If $B>t_1$, pin $B$ too and set $t_2=\max(A_0-U-B,0)/6$; the vector is $[U,B,t_2,\ldots,t_2]$ with six $t_2$ entries.

No ordering of the hazards is assumed. In the interval implementation, a floor is pinned only when its lower endpoint exceeds the relevant upper water-level endpoint. If rounding makes that comparison ambiguous, the code drops the floor (or both floors in the first branch), enlarging the relaxed domain and therefore preserving a lower bound. The returned interval arithmetic is outward-rounded and callers take its lower endpoint. The three former `inv7` call sites (initial, prefix $b$, and refined hazard $B$) now call `inv8`. There is no `inv7` symbol or seven-**total**-coordinate bound left; the divisor/power $7$ in inv8 intentionally counts the seven coordinates remaining after one of eight is pinned.

Exact checks include
\[
 \operatorname{inv8}(4/5,0)=(10/9)^8=\frac{100000000}{43046721}
 \approx2.323057312541877,
\]
strictly below $\operatorname{inv7}(4/5,0)=(35/31)^7$, and
\[
 \operatorname{inv8}(1,1/2,1/4)=\frac{509607936}{148035889}
 \approx3.44246209106766,
\]
again strictly below the corresponding inv7 value. Thus inv8 is the sound but weaker eight-coordinate refinement; the old cover cannot simply be reused.

## Numeric and arithmetic checks

`python3 -B ../drop/replay.py` passed all exact rational parts, including the nine-cost witness tree (129 words), raw telescoping at $m=8$, the first-drop adjoint dual-number identity, and the inv7 counterexamples. Separate exact checks passed the cap identities above, the logarithm $\log 2$ bracket and degree-23 atanh tail ($\mathrm{tail}<2^{-42}$), and seeded exact-rational inv8 branch/vector regressions. The randomized regressions are diagnostics, not a substitute for the water-filling proof above.

The exponential remains the degree-ten Taylor lower sum at nonnegative arguments; the logarithm range guard and all division guards remain unchanged. The executable requires IEEE binary64, round-to-nearest, `FLT_EVAL_METHOD=0`, gradual underflow, no floating contraction, and no fast math. Its startup layout/rounding/subnormal checks passed on every invoked slice. The outer width guard is $10^{-6}$, the per-slice node guard is $150000000$, and the inner tolerances remain $.0006$, $.001$, $.002$ with their original width scaling. A guard, arithmetic abort, or missing slice is not a PASS; none occurred in this run.

## Reproduction

From this directory, the build and complete sequential replay are:

```sh
g++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off -fno-pie -no-pie \
  verify_order_split_witness_cap_inv8.cpp -o /tmp/bellam-drop-nine-order-split
set -euo pipefail
for j in $(seq 0 29); do
  printf 'BEGIN %d\n' "$j"
  /tmp/bellam-drop-nine-order-split "$j"
  printf 'END %d\n' "$j"
done 2>&1 | tee /tmp/bellam-drop-nine-cover.log
python3 -B ../drop/replay.py
sha256sum verify_order_split_witness_cap_inv8.cpp
```

The following standalone exact check reproduces the new cap identities, the two quoted inv8 values, and the logarithm constants (Python 3.11+ standard library only):

```sh
python3 -B - <<'PY'
from fractions import Fraction as Q
T0=Q(454362,100000); T1=Q(448146,100000)
Kw9=Q(44814591370690667,10**16)
Uold=Q(817566823906909671,10**18)
Unew=Q(8175668239069014854613409629559547932914478684938624341724290736013255,10**70)
assert Unew/(1-Unew)<Kw9<T1<Q(568,125)<Q(91,20)
assert T1-Kw9==Q(8629309333,10**16) and T0-T1==Q(777,12500)
assert T1/(1+T1)==Q(224073,274073)
assert Uold<T1/(1+T1) and Unew<T1/(1+T1)<Q(204903,250000)
assert 1/(1+T1)==Q(50000,274073)>Q(1,8)
def inv(m,A,u,b=Q(0)):
    if b>u: u,b=b,u
    t0=A/m
    if u>t0:
        t1=max(Q(0),A-u)/(m-1)
        if b>t1:
            t2=max(Q(0),A-u-b)/(m-2)
            return 1/((1-u)*(1-b)*(1-t2)**(m-2))
        return 1/((1-u)*(1-t1)**(m-1))
    return 1/(1-t0)**m
assert inv(8,Q(4,5),Q(0))==Q(100000000,43046721)
assert inv(8,Q(4,5),Q(0))<inv(7,Q(4,5),Q(0))
assert inv(8,Q(1),Q(1,2),Q(1,4))==Q(509607936,148035889)
partial=sum(Q(2,i*3**i) for i in range(1,64,2))
tail=lambda i: Q(2,i*3**i)/(1-Q(1,9))
lo,hi=Q(0x162e42fefa39ee,2**53),Q(0x162e42fefa39f0,2**53)
assert lo<partial<partial+tail(65)<hi and tail(25)<Q(1,2**42)
print('PASS exact cap, inv8, and logarithm premises')
PY
```

The observed build host reported `Apple clang version 21.0.0 (clang-2100.1.1.101)` through `g++`. The compiler emitted only the unused/deprecated `-no-pie` warnings on this arm64 host; the runtime arithmetic checks passed. Counts are local observed counts, not a cross-platform constant: rerun all slices on the stated arithmetic platform rather than comparing only to the old eight-cost archive.

## Observed closed-cover counts

The process exited 0. An independent parse found exactly one PASS for every index $0$ through $29$, no `stop` line, and the following outer recursion visits (including internal outer nodes, excluding inner $P/h/b$ subdivisions):

```text
PASS 0 6643703
PASS 1 820911
PASS 2 303647
PASS 3 150911
PASS 4 64091
PASS 5 79353
PASS 6 85471
PASS 7 81931
PASS 8 76443
PASS 9 38233
PASS 10 11839
PASS 11 4827
PASS 12 2001
PASS 13 1255
PASS 14 1061
PASS 15 981
PASS 16 475
PASS 17 435
PASS 18 409
PASS 19 295
PASS 20 269
PASS 21 121
PASS 22 109
PASS 23 103
PASS 24 95
PASS 25 91
PASS 26 91
PASS 27 39
PASS 28 39
PASS 29 39
```

The independently summed total is **8,369,268**. Subtotals for slices $0$–$4$, $5$–$8$, $9$–$15$, and $16$–$29$ are respectively **7,983,263**, **323,198**, **60,197**, and **2,610**.

## Gaps

* The cover does not re-prove attainment, full activation, the inherited ordered/chamber theorems, or the strict decrease of $\gamma_k$; these remain cited dependencies.
* One- and two-inactive-positive-rank branches remain open at nine costs, as does the unrestricted active-to-diagonal reduction outside this first-drop step; see [../../nine-lab/README.md](../../nine-lab/README.md).
* The global diagonal minimum remains open, including the documented exterior band $0.090<a_8<0.248$; no sharp $\gamma_9$ follows.
* This is directed binary64 computer arithmetic, not an exact-rational or Lean replay of every sign. The startup test does not by itself prove that DAZ is disabled; the external no-FTZ/no-DAZ contract remains required.
