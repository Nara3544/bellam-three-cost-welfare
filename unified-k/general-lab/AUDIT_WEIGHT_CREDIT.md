# Audit of the final weight-credit extension

## Verdict and scope

I independently reviewed [MASS.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/general-lab/MASS.md), [verify_mass.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/general-lab/verify_mass.py), and the earlier [AUDIT_MASS.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/general-lab/AUDIT_MASS.md), together with the cited collapse, live-block, prefix, and canonical-tree definitions.

* The unchanged script passes all four calls: the older `1/56` and `1/26` tests and the new credit tests `1/54` and `1/25`. The optimized-mode defect identified in AUDIT_MASS is repaired: `python3 -O -B verify_mass.py` exits 1 rather than printing a certificate.
* I found no algebraic, normalization, root-weight, `d/C`, interval-direction, or odds-conversion counterexample to the **current** `1/54` and `1/25` claims. The root-weight inequality is not missing a factor of `Q`.
* A stronger analytic root-weight bound is available. Conditional on the same upstream theorems plus the additional facts identified below, exact full-domain replays support a **proposed** `eta>1/53` for one inactive rank with the existing rounded `S=4.5436`, and `eta>1/24` for two inactive ranks using the finer published seven-cost pin and an adaptive exact cover. These stronger claims are **not** implemented in MASS.md or verify_mass.py. The two-rank margin is below `10^(-6)` in the displayed replays and must not be inferred from a float diagnostic or a coarse grid.
* All conclusions remain conditional exclusions of sufficiently small inactive mass. They do not prove full activation, determine `gamma_9`, or replace the unrestricted shorter-support theorems. As in AUDIT_MASS, I did not rerun the very large localization proofs.

## 1. Exact replay of the unchanged files

From any working directory, I ran:

```sh
python3 -B /Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/general-lab/verify_mass.py
```

Output:

```text
PASS 7 56 False 14194799787113035223757712171549757887/18725199879554565995931625366210937500
PASS 6 26 False 2115352834612052396393346969231325960201/2812500000000000000000000000000000000000
PASS 7 54 True 108424054260667230143488486480050581069482783329193438268149/147313434993080991070109233260154724121093750000000000000000
PASS 6 25 True 184141251907648223635354798305629809311067458037605440533545878620439/252209406399343530815416943479394531250000000000000000000000000000000
```

I also ran:

```sh
python3 -O -B /Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/general-lab/verify_mass.py
```

It exited with status 1 and printed:

```text
Assertions required; disable Python optimization
```

For the two credit calls, independent exact recomputation gave the following summaries. Here `B` is the maximum interval upper bound and the margin is the actual script assertion margin, namely `n*g-B` for one rank and `n*g-B*n/(n-1)` for two ranks, where `g=1-T/S`. Decimals are displays; the fractions printed above and the assertions are exact.

| Case | `B` | Claimed-test margin | Next-integer margin | Continuous reciprocal |
| --- | ---: | ---: | ---: | ---: |
| one, `m=7`, `n=54` | 0.7360092734634807 | `+0.0025152445398646927` | `n=53`: `-0.011161135423160221` | 53.8160884279 |
| two, `m=6`, `n=25` | 0.7301125463024266 | `+0.015357989493530882` | `n=24`: `-0.01700035383848977` | 24.5249444521 |

For two ranks, dividing the script margin by `n/(n-1)` gives the equivalent margin `(n-1)g-B`; this explains the different normalizations used in AUDIT_MASS. The `F(n,n-1)` negation factor is correct.

## 2. Actual root weights and `d/C`

Let `x_i=f_i(1-c_i)` on a live root rank, and let `v_i` be its selected child value. The canonical threshold decomposition in [THEOREM.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/finite-support/THEOREM.md) gives `v_i<=c_i`; the high-value normalization gives `c_i<1`. Since `E(v)=sum_j f_j(v-c_j)_+<=v`,

```text
L(v_i)=E(v_i)/F <= v_i/F <= c_i/F <= 1/F=C.
```

With normalized root gain `x_i/F`, the derivative-weight convention in [canonical_k.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/breaker/canonical_k.py) gives

```text
w_i=(x_i/F)/L(v_i)=x_i/E(v_i) >= x_i/c_i >= x_i.
```

The retained live root gains sum to `z`, so with `X=z/C=sum_live x_i`,

```text
W >= sum_root w_i >= X = z/C >= 1/(K+1).
```

The last inequality is high equality plus the score ceiling, equivalently `C<=(K+1)z` from [LIVE_BLOCK.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/LIVE_BLOCK.md). Thus the extension's basic weight bound is valid with the repository's normalization.

For the debit ratio, `d=C-1-z+mu`, `z<=(1-b)a<=a`, and `mu>=0` imply `d>=C-1-a`. Since `C>=C0`,

```text
d/C >= 1-(1+a)/C >= 1-(1+a)/C0 = (C0-1-a)/C0 = y.
```

Also `K Q c_1>d` gives

```text
Q c_1/C > d/(K C) >= y/K >= y/T.
```

Using `W>=X` gives `Q c_1 W/z=(Q c_1/C)(W/X)>y/T`, hence `(z-Qc_1W)/z<1-y/T`. Using `W>=X>=1/(K+1)>=1/(T+1)` gives `(C+dW)/C>=1+y/(T+1)`. These are exactly the directions used in MASS.md. The fraction still requires the positive denominator `z-Qc_1W`; FIXED_LIVE_COLLAPSE §3 supplies that positivity at the candidate with `J_0>0`, and it should remain explicit in any implementation.

### Exact witness sanity check

I constructed the exact nine-cost diagonal tree from [witnesses_k8_9_10.json](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/breaker/witnesses_k8_9_10.json), recorded every root edge, and checked the rational identities directly. All eight root children satisfied `v_i<=c_i` and `w_i=x_i/E(v_i)`. Rounded values were:

| Quantity | Value |
| --- | ---: |
| `C` | 1.7073087638081719 |
| `X=z/C` | 0.27822344836643215 |
| total live nonroot `W` | 2.401502990331841 |
| root-only weight | 2.2148794498694184 |
| `sum_root x_i/c_i` | 1.057235357905005 |
| `X/(1-X)` | 0.38547033390976776 |
| `d/C` | 0.13605941528531387 |
| `y=D/C0` | 0.11097471337757668 |

The exact checks `W>=root weight>=sum x_i/c_i>=X/(1-X)>=X` and `d/C>=y` all passed. This witness is fully active, so this is a normalization and arithmetic check, not an attaining inactive-profile counterexample.

## 3. Existing interval certificate

The existing 2,000 intervals are `[i/1000,(i+1)/1000]`, `i=0,...,1999`, and therefore cover the whole reduced domain `[0,2]`. The endpoint choices are conservative: right endpoint for the numerator, left for `C0`, `T-a`, and `D`. For `x>=0`, the integer-square-root routine satisfies

```text
down(x) <= sqrt(x) < down(x)+10^(-10).
```

Clipping the radical difference before squaring is valid on the physical domain. The derivative

```text
y'(a)=a(1+1/m)(1-a/m)^(m-1)>=0
```

and the decrease of `(1-y/T)/(1+y/(T+1))` in `y` make the left-endpoint credit multiplier conservative. The `C0<T+1` domain reduction and the two-rank negation conversion are also correct. I found no optimized-mode or closed-cover hole in the unchanged script.

## 4. Stronger analytic `W` bound (proposed extension)

The root estimate can be sharpened using `v_i<=c_i`, rather than only `v_i<=1`. Put `r_i=1-c_i`, `S_live=sum_live f_i=1-F`, and `X=sum_live f_i r_i=z/C`. Then

```text
W >= B_root = sum_live f_i r_i/(1-r_i).
```

The function `phi(r)=r/(1-r)` is convex on `[0,1)`. Jensen gives

```text
B_root >= S_live phi(X/S_live)
       = X/(1-X/S_live)
       >= X/(1-X) >= 1/K,
```

where the last step uses `S_live<=1` and `X>=1/(K+1)`. More precisely, since `S_live=(C-1)/C` and `X=z/C`,

```text
W >= z(C-1)/(C(C-1-z)),
W/X >= (C-1)/(C-1-z).
```

High equality gives `z>=C/(K+1)`, while collapsed positivity gives `C-1-z>0`. Consequently `K(C-1)>1`. Also `z<=a` gives `C<=(K+1)z<=(K+1)a<=(T+1)a`, and the radial bound `C/Q<K+1` with `Q<=1` gives `C<T+1`. Combining these inequalities yields the additional physical-domain restriction `a>1/K>=1/T`.

For `a>1/T`, define

```text
C_a=(T+1)min(a,1),   x_a=C_a-1,
f_a=x_a/(T x_a-1),
r_a=(T+1)x_a/(T x_a-1),
p_a=r_a/T.
```

On the feasible domain, the lower envelopes

```text
f(C,K)=(C-1)/(K(C-1)-1),
r(C,K)=(K+1)(C-1)/(K(C-1)-1)
```

are decreasing in both `C` and `K`. Since `C<=C_a` and `K<=T`, they give `W>=f_a` and `W/X>=r_a`. Therefore

```text
(C+dW)/C >= 1+y f_a,
(z-Qc_1W)/z < 1-y p_a,
```

and the credit multiplier can be strengthened to

```text
H(a) * (1-y p_a)/(1+y f_a).
```

For interval arithmetic, `y` is increasing while `f_a` and `p_a` are nonincreasing in `a` (constant after `a=1`). On an interval `[l,u]`, use `y(l)` and evaluate `f_a,p_a` at `min(u,1)`. If `1-y(l)p_a>0` is false, the positive collapse denominator rules out that interval; otherwise an upper bound is

```text
H_upper * (1-y(l)p_a)/(1+y(l)f_a).
```

Intervals with `u<=1/T` contain no physical point under the additional domain restriction. This is the exact procedure replayed below.

### Stronger exact results

| Claim | Exact cover | Best upper `B` | Assertion margin | Result |
| --- | --- | ---: | ---: | --- |
| one rank, rounded `S=4.5436`, `eta>1/53` | uniform 4,000 intervals on `[0,2]` | 0.7243127914802474 | `+0.0005353465600730342` | pass |
| two ranks, finer `S_7`, `eta>1/24` | adaptive, initial 2,000, split 16 | 0.7173349762309731 | `+5.034470746201336e-07` | pass; 5,540 leaves |
| two ranks, finer `S_7`, independent replay | adaptive, initial 1,000, split 8 | 0.7173352040762028 | `+2.6569553058781756e-07` | pass; 3,688 leaves; exact tiling checked |

The finer pin is `r_7=82224527686805553/10^17` and `S_7=r_7/(1-r_7)=4.625729558014141...`, from the published seven-cost lower pin recorded in AUDIT_MASS. It is not the rounded `S=4.625` used by the current script.

Negative controls matter. A full uniform 2,000-interval cover gave one-rank rounded-`S` `n=53` margin `-0.00040983479504489334`; a full uniform 2,000-interval two-rank rounded-`S` `n=24` test gave `-0.005636248171667894`; and even a full uniform 16,000-interval two-rank fine-`S` test gave `-0.00023736252952848068`. These negative results do not disprove the claims, but they show that the successful stronger certificates require the stated refinement and, for two ranks, the finer pin. I do not claim `1/52` or `1/23`.

## 5. Exact replay of the stronger certificates

The following is the complete stdlib replay used for the three positive results above. `best` and `margin` remain `Fraction` objects; floats are used only for display and for choosing which adaptive leaf to refine. The final maximum, margin assertion, and adaptive tiling checks are exact. Every initial and refined cover is over `[0,2]`, not merely `[0,1]`.

```python
from fractions import Fraction as F
from math import isqrt
import heapq
T=F(448146,100000)
def down(x): return F(isqrt(int(x*10**20)),10**10)
def upper(lo,hi,m):
    if hi<=1/T: return F(0)
    ep=min(hi,F(1)); x=(T+1)*ep-1
    f=x/(T*x-1); p=(T+1)*x/(T*(T*x-1))
    C=(1-lo/m)**(-m); D=C-1-lo; y=D/C
    h=hi/C*max(F(0),down(T-lo)+F(1,10**10)-down(D))**2
    b=1-y*p
    return F(0) if b<=0 else h*b/(1+y*f)
def margin(m,S,n,inactive,best):
    g=1-T/S
    return n*g-best*(F(n,n-1) if inactive>1 else F(1))
def uniform(m,S,n,inactive,N):
    best=F(0)
    for i in range(N):
        lo=F(2*i,N); hi=lo+F(2,N)
        best=max(best,upper(lo,hi,m))
    mar=margin(m,S,n,inactive,best)
    print('uniform',m,n,N,'best',float(best),'margin',float(mar),'PASS',mar>0)
    assert mar>0
def adaptive(m,S,n,inactive,initial,split):
    g=1-T/S; target=(n if inactive==1 else n-1)*g
    heap=[]; serial=0
    for i in range(initial):
        lo=F(2*i,initial); hi=lo+F(2,initial); u=upper(lo,hi,m)
        heapq.heappush(heap,(-float(u),serial,lo,hi,u)); serial+=1
    iterations=0
    while heap[0][4]>target and iterations<30000:
        _,_,lo,hi,_=heapq.heappop(heap)
        for j in range(split):
            l=lo+(hi-lo)*F(j,split); h=lo+(hi-lo)*F(j+1,split)
            u=upper(l,h,m)
            heapq.heappush(heap,(-float(u),serial,l,h,u)); serial+=1
        iterations+=1
    leaves=sorted((lo,hi,u) for _,_,lo,hi,u in heap)
    assert leaves[0][0]==0 and leaves[-1][1]==2
    assert all(a[1]==b[0] for a,b in zip(leaves,leaves[1:]))
    best=max(u for _,_,u in leaves); mar=margin(m,S,n,inactive,best)
    print('adaptive',m,n,initial,split,'iterations',iterations,'leaves',len(leaves),'best',float(best),'margin',float(mar),'cover PASS','PASS',mar>0)
    assert mar>0
uniform(7,F(45436,10000),53,1,4000)
r7=F(82224527686805553,10**17); S7=r7/(1-r7)
adaptive(6,S7,24,2,2000,16)
adaptive(6,S7,24,2,1000,8)
```

Run it with `python3 -B` and assertions enabled. Its output was:

```text
uniform 7 53 4000 best 0.7243127914802474 margin 0.0005353465600730342 PASS True
adaptive 6 24 2000 16 iterations 236 leaves 5540 best 0.7173349762309731 margin 5.034470746201336e-07 cover PASS PASS True
adaptive 6 24 1000 8 iterations 384 leaves 3688 best 0.7173352040762028 margin 2.6569553058781756e-07 cover PASS PASS True
```

For one rank, positive margin `53g-B>0` gives `eta>g/B>1/53`. For two ranks, positive margin `24g-B*(24/23)>0` gives `B<23g`, hence `eta/(1-eta)>g/B>1/23`, equivalently `eta>1/24`.

## 6. Objections and integration cautions

1. **Do not attribute the stronger results to the unchanged files.** The current repository certificate proves `1/54` and `1/25`; the `1/53` and `1/24` results above are proposed extensions requiring the derivation and replay in this report.
2. **The two-rank result is pin- and cover-sensitive.** It uses the finer rational `S_7`, not rounded `4.625`, and its displayed exact margins are only `5.03e-7` and `2.66e-7`. A coarse grid, a partial `[0,1]` cover, or floating-point comparisons is not an acceptable substitute. The adaptive heap is only a refinement scheduler; the exact tiled cover and final `Fraction` margin are the certificate.
3. **Additional upstream facts are used by the stronger bound.** In particular, it uses the root cutoff `v_i<=c_i`, exact live mass `S_live=1-F`, collapsed positivity `C-1-z>0`, the radial `C/Q<K+1`, and the finer unrestricted seven-cost pin. These are cited dependencies, not assertions proved by verify_mass.py. If any is withdrawn, the stronger result must be withdrawn too; the basic `W>=z/C` and current `1/54`/`1/25` audit above does not need the Jensen refinement.
4. **Keep denominator positivity explicit.** The credit manipulation divides by `z-Qc_1W` and by the positive credit factors. The collapse candidate supplies the former; intervals whose conservative upper factor is nonpositive must be discarded only for that stated reason, not merely to improve a numerical maximum.
5. **Scope is unchanged.** These are conditional small-`eta` obstructions at an attaining finite seller with a proved unrestricted shorter-support comparison. They are not a full activation theorem or a determination of the nine-cost constant.

No git commands or delegation were used, and no project file other than this audit was written.
