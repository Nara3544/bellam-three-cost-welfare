# A sharper order dual for `j=2`

## Status

**Proved:** the first-rank prefix majorant in §2, the resulting continuous
two-state DP upper bound, and the multiplier identity in §5.  **Floating
only:** the outer maxima, grid values, optimiser seeds, and random-path checks
in §§3–4.  There is no directed-rounding argument or outer cover here.  Thus
`k=10` and `k=11` are below 1 in all the reported floating searches, but are
not formally excluded by this directory.  The self-contained implementation is
[sharp.py](sharp.py).

The best observed values at the finest grid reported here (`n=240`, `ny=90`)
are:

| k | T | best observed dual | margin below 1 | candidate |
|---|---:|---:|---:|---|
| 9 | 4.48146 | 0.9743000358 | 0.0256999642 | local outer search |
| 10 | 4.433 | 0.9863621612 | 0.0136378388 | local outer search |
| 11 | 4.396 | 0.9963432101 | 0.0036567899 | pinned direct maximiser |

For comparison, the direct floating values of `F` at the pinned maximisers are
`0.9740433443`, `0.9860033130`, and `0.9959410643`.  The previous order-dual
README reported maxima `0.9855`, `1.0001`, and `1.0107`; those baseline numbers
use its own grids and are included only as a comparison.

## 1. Setting

Let `N=k-3`, `P_0=1`, `P_i=P_{i-1}(1-a_i)`, `P_N=q`, `W_i=a_iY_i`, and
`S_i=sum_{l<i}W_l`.  The profits are ordered as
`Y_1=1-s>=Y_2>=...>=Y_N>0`, and `R=S_{N+1}`.  Put

```
U_i=1-P_{i-1}Y_i,  H_i=U_i-w,  A=1-w/s,
R_t=1/q-1+w-m,  z_i=T A U_i/m,
kappa(t)=2(1-t^(-1/2)),
phi_i=(z_i-t) kappa(t)/t                         (on z_i>=t).
```

The function being bounded is

```
F=q sum_i W_i [T(1-Y_i+S_i-w)-m+T w phi_i]/H_i.
```

The script uses `max(0,z_i-t)` in `phi_i`; this agrees with the formula on the
admissible branch.  As in `../order-dual/README.md`, the low-cost parameter is
relaxed to `s`.  The closed outer relaxation used by the script is

```
0<=w<s<1, 0<q<1, m>0, t>=1, R_t>=0,
m<=T(s-w),                 q(1-w/s)>=0.345,
q<=T/(T+1),                (T+1)R_t>=1/q,
t<=T(s-w)/m,
m>=1/q-1+w-(1-s)N(1-q^(1/N)).
```

The last inequality is the AM–GM lower bound on `m`.  Also `H_i>=s-w>0` and
`U_i>=s`, so the low-charge branch and all denominators are valid.

## 2. Proved first-rank majorant and DP

Fix the outer point `o=(s,w,t,q,m)` and two additional coordinates
`x=a_1` and `y=Y_2`, with `0<x<1`, `q<=1-x`, and `0<y<=Y_1`.  Write `P_1=1-x`.
Define `Sigma_1=0`, `Sigma_2=xY_1`, and, for `i>=3`,

```
Sigma_i^old = Y_1 (i-1) (1-P_{i-1}^(1/(i-1))),
Sigma_i^new = xY_1 + y (i-2)
              (1-(P_{i-1}/P_1)^(1/(i-2))),
Sigma_i     = min(Sigma_i^old,Sigma_i^new).
```

**Proof that `S_i<=Sigma_i`.**  The old bound is the previous AM–GM bound:
`Y_l<=Y_1` and the product of the first `i-1` survival factors is `P_{i-1}`.
For the new bound, separate rank 1 exactly:

```
S_i=xY_1+sum_{l=2}^{i-1} a_lY_l.
```

For `l>=2`, `Y_l<=y`, and the survival product over `l=2,...,i-1` is
`P_{i-1}/P_1`.  AM–GM applied to those `r=i-2` hazards gives
`sum a_l<=r(1-(P_{i-1}/P_1)^(1/r))`.  Taking the minimum of two upper bounds
preserves the inequality.  At `i=2` both expressions equal `xY_1`.

The coefficient of `S_i` in `F` is `qW_iT/H_i>=0`.  Consequently, replacing
every `S_i` by `Sigma_i` gives a pathwise upper bound `F<=F^Sigma`.

For a real multiplier `nu`, add `nu(R-R_t)`.  On an actual path `R=R_t`, so
`F<=F^Sigma+nu(R-R_t)` for every `nu`.  For fixed `(o,x,y,nu)`, maximize the
right side over ordered paths with terminal `P_N=q`.  After the first two
stages, the exact state is only `(P,C)`, where `C` is the previous profit:

```
V_{N+1}(q,C)=0,
V_i(P,C)=max_{q<=P'<=P, 0<=Y<=C}
  [r_i^Sigma(P,P',Y)+nu(1-P'/P)Y+V_{i+1}(P',Y)],       i>=3,
```

where `r_i^Sigma` is the stage reward with `S_i` replaced by `Sigma_i(P)`.
Stage 2 is a one-dimensional maximization over `P_2`, with `Y_2=y` fixed, and
stage 1 is direct.  Call the resulting value `D_nu(o,x,y)`, including the
`-nu R_t` term.  Then

```
F<=D_sharp(o):=max_{x,y} min_nu D_nu(o,x,y).
```

The maximum over `x,y` is essential: an actual path uses its own `a_1,Y_2`.
For each fixed `x,y`, the path set is restricted and `Sigma_i<=Sigma_i^old`;
hence this continuous bound is also no larger than the previous dual at the
same outer point.

The floating script evaluates a grid restriction of this DP.  A grid maximum
can **underestimate** the continuous dual; it is not a rigorous upper cover.

## 3. Floating outer maxima and refinement

The table entries are the maximum of the pinned and local candidates at each
grid, not a certified global outer maximum.  Every entry uses 24 multiplier
bisection steps and `0<=nu<=32`.  `n` is the number of `P` intervals and `ny`
is the number of profit nodes.  Full per-candidate output is in
[candidates.txt](candidates.txt).

| k | n=40, ny=30 | n=80, ny=50 | n=160, ny=70 | n=240, ny=90 |
|---|---:|---:|---:|---:|
| 9 | 0.9741062438 | 0.9742691271 | 0.9742930534 | 0.9743000358 |
| 10 | 0.9861154615 | 0.9863039723 | 0.9863540904 | 0.9863621612 |
| 11 | 0.9960341616 | 0.9962992875 | 0.9963351694 | 0.9963432101 |

The increases with refinement are the expected grid effect.  In particular,
the `k=11` value remains below 1 by about `0.00366` at `n=240`.

At the separate bad-region candidates, the `n=240` values are `0.9431371329`
(`k=9`), `0.9709000475` (`k=10`), and `0.9886930825` (`k=11`).  Forced searches
with `a_1>=0.15` (seeds 201, 202, 203) stayed at approximately `0.92303`,
`0.92300`, and `0.92381` at `n=160`.  Thus the result is not obtained only by
searching with a tiny first hazard.

The outer searches used corrected feasible samplers and several seeds,
including seeds 101–103 for the unrestricted searches and 201–203 for the
non-small-`a_1` searches.  Fine local searches from the pinned maximisers are
included in the candidate file.  These are floating optimiser results, not an
enumeration of the outer domain.

## 4. Random and known-path checks

All checks below compare the **direct** `F` with the bound at the path's own
converted outer coordinates.  The initial grid is `n=20,ny=15`; the 20 closest
cases and every initial violation are rechecked at `n=40,80,160`, with
`0<=nu<=32`.  A deficit means `F-bound`; negative values are margins.

| check | k=9 | k=10 | k=11 |
|---|---:|---:|---:|
| broad random admissible paths | 2,000 | 2,000 | 2,000 |
| initial / refined violations | 0 / 0 | 0 / 0 | 0 / 0 |
| worst refined deficit | -0.0009407792 | -0.0023446473 | -0.0027510129 |
| minimum pathwise-majorant slack | 0.0000922802 | 0.0002872936 | 0.0003730698 |
| fixed-terminal continuous paths | -- | 1,000 | 1,000 |
| fixed-terminal failures | -- | 0 | 0 |
| fixed-terminal worst deficit | -- | -0.0003386353 | -0.0004073030 |
| pinned `F-bound` at `n=240` | -0.0002525359 | -0.0003415818 | -0.0004021458 |

The broad sampler includes forced `a_1<0.02` and forced `a_1>=0.15` regimes,
ordered profit drops, and both original and relaxed feasibility filters.  The
fixed-terminal sampler preserves `q,R,a_1,Y_2` while continuously perturbing
the remaining hazards and ordered profits.  Full output is in
[validation.txt](validation.txt), [fixed.txt](fixed.txt), and
[known.txt](known.txt).

`self-test` additionally checks 5,000 random ordered prefixes, 1,000 random
multiplier identities, encoder/decoder round trips, and a brute-force three
stage grid.  Its minimum prefix slack was `-1.67e-16` (roundoff), its maximum
identity error was `1.22e-15`, and its brute-force DP error was `-1.11e-16`.
See [self-test.txt](self-test.txt).

## 5. Idea 1: exact-prefix multipliers (proved alternative)

Write the stage reward as `b_i+c_iS_i`, where

```
W_i=a_iY_i,  c_i=q T W_i/H_i,
b_i=q W_i [T(1-Y_i-w)-m+T w phi_i]/H_i.
```

For arbitrary constants `lambda_1,...,lambda_{N-1}`, put
`lambda_0=lambda_N=0`.  Adding the zero terms
`lambda_i(S_{i+1}-S_i-W_i)` gives the exact identity

```
sum_i(b_i+c_iS_i)
 =sum_i[b_i-lambda_i W_i+(c_i-lambda_i+lambda_{i-1})S_i].
```

Since `0<=S_i<=Sigma_i^old`,

```
F<=sum_i[b_i-lambda_i W_i
         +(c_i-lambda_i+lambda_{i-1})_+ Sigma_i^old].
```

Adding `nu(R-R_t)` and taking the same `(P,C)` DP therefore gives another
valid upper bound for every choice of `lambda`.  `lambda=0` reproduces the
previous dual exactly.  This avoids a third state coordinate, but it did not
beat the first-rank bound in the final comparisons.

At the pinned points, the `lambda=0`, `n=160` values are `0.9749680400`,
`0.9870139960`, and `0.9969510804`, versus first-rank values `0.9742869945`,
`0.9863333287`, and `0.9963351694`.  A fixed nonzero test vector
`lambda_i=linspace(-0.35,0.25,N-1)` also passed 2,000 broad random paths for
each `k`, with zero refined violations; the worst refined deficits were
`-0.0162462`, `-0.0294952`, and `-0.0350256`.

For that same fixed vector, the best observed outer-search values are:

| k | n=40 | n=80 | n=160 |
|---|---:|---:|---:|
| 9 | 0.9986615971 | 0.9989815536 | 0.9990051318 |
| 10 | 1.0181448933 | 1.0183379663 | 1.0184360927 |
| 11 | 1.0375698573 | 1.0380687318 | 1.0382278694 |

These are results for **one fixed constant vector**, not a maximum over all
multiplier functions.  They do not meet the goal at `k=10,11`, so the
first-rank bound is the delivered bound.  The complete auxiliary outputs are
in [multiplier-search-9.txt](multiplier-search-9.txt),
[multiplier-search-10.txt](multiplier-search-10.txt), and
[multiplier-search-11.txt](multiplier-search-11.txt).

## 6. Refuted or invalid shortcuts

### Reverse order alone (idea 2)

Define `G_i=S_i-Y_i(1-P_{i-1})`.  Order gives `Y_l>=Y_i` for `l<i`, and
`1-P_{i-1}=sum_{l<i}a_lP_{l-1}<=sum_{l<i}a_l`.  Hence

```
G_i=sum_{l<i}a_l(Y_l-Y_i)
    +Y_i(sum_{l<i}a_l-(1-P_{i-1}))>=0.
```

This is a **lower** bound on `S_i`, not the required upper bound.  In the
rewritten beta, `G_i` has a nonnegative coefficient, so dropping it lowers
the value.

A strict counterexample is in [counterexamples.txt](counterexamples.txt):
`k=9`, `s=.08`, `b=.07`,
`w=10^-8`, `t=1`, `a=(10^-6,.06,.08,.10,.12,.14)`, and
`Y=(.92,.89,.89,.89,.89,.89)`.  All original strict margins are positive
(the smallest is `10^-8`).  Here

```
q=0.589031986967424, m=0.25269976182328474,
F=0.9338068947135368, F_drop_G=0.8808088573257113,
F-F_drop_G=0.05299803738782549.
```

### Larger `s` as a dual domination (idea 4)

The proposed removal does not follow for the dual.  In the limit
`a_1=w=0,t=1`, actual `F` is independent of `s` for a fixed suffix, while the
old dual decreases as `s` increases.  Thus excluding a larger-`s` dual point
does not exclude the smaller-`s` dual point.

The strict numerical counterparts in
[counterexamples.txt](counterexamples.txt) use the same hazards and suffix
profits with `b=.07,w=10^-8,t=1`:

| s | actual `F` | old dual (`n=80`) |
|---:|---:|---:|
| .08 | 0.9338068947 | 0.9734547789 |
| .10 | 0.9338070866 | 0.9678353426 |

So the old dual moves down by `0.0056194363` while actual `F` does not move
down.  This refutes the dual-domination inference; it is not a proof of the
weaker actual-`F` monotonicity statement in every regime.  Idea 4 is therefore
not used.

## 7. Reproduction and exit codes

Run from this directory with system Python, NumPy, and SciPy.  The environment
variables limit numerical libraries to one thread per command.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B sharp.py self-test
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B sharp.py counterexamples
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B sharp.py known
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B sharp.py candidates --bad
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B sharp.py validate --count 2000 --seed 7700
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B sharp.py fixed --count 1000 --seed 2000
```

All six commands exited **0**.  `candidates --bad` writes its output to the
terminal; the saved copy is [candidates.txt](candidates.txt).  The validation
commands return 1 if a refined violation is found.

The floating outer searches also completed with exit 0:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B sharp.py search 9 101 20 --n 16 --ny 12 --its 10
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B sharp.py search 10 102 20 --n 16 --ny 12 --its 10
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B sharp.py search 11 103 20 --n 16 --ny 12 --its 10
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B sharp.py search 9 201 20 --n 16 --ny 12 --its 10 --min-a1 .15
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B sharp.py search 10 202 20 --n 16 --ny 12 --its 10 --min-a1 .15
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B sharp.py search 11 203 20 --n 16 --ny 12 --its 10 --min-a1 .15
```

The fixed-multiplier searches also exited 0:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B sharp.py search-multiplier 9 301 20 --n 16 --ny 12 --its 10
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B sharp.py search-multiplier 10 302 20 --n 16 --ny 12 --its 10
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B sharp.py search-multiplier 11 303 20 --n 16 --ny 12 --its 10
```

Exit 0 from a search means that the time-limited floating search completed,
not that a proof or cover completed.  No repository files outside this
directory are needed by `sharp.py`.
