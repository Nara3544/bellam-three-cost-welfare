# Self-bound DP for k=9, j=2: partial result

## Status

This directory does **not** contain a certificate for the full case
`k=9, j=2, N=6, T=448146/100000`.

* **Proved here:** the rewritten beta identity and the low-charge domain
  argument; the outer AM-GM and bounded-root reductions; and `F < 1` on three
  explicit, guaranteed-admissible boxes evaluated by `direct_point.cpp`.
* **Numerical evidence:** the floating maximiser `F = 0.9740438546731555` and
  the floating DP value `0.9720483374544273` at a 16 by 16 grid. This completes
  the requested floating calibration stage (a), within 0.205% of 0.97404.
* **Not proved:** a rigorous DP bound below 1 at the maximiser, dominance by a
  certified DP bound, or a cover of the admissible set. Stages (b) and (d) are
  therefore not complete. Stage (c) has local timings but no defensible total
  outer-box estimate.

All DP majorant, residual, boundary-DP, random-dominance, and cover outputs are
**experimental diagnostics**, not certified upper bounds. In particular, the
endpoint-specific Hessian majorant has the interior-transition proof gap
described in section 6. The JSON field `proof_status` records this distinction.
Only `direct_point.cpp` emits `certified` in the proved sense; DP programs emit
`bound_below_1`, and the cover emits `below_1_experimental`.

The input bound is taken from [../self-bound/README.md](../self-bound/README.md).
The earlier naive interval DP in
[../self-bound-cover/README.md](../self-bound-cover/README.md) is not used.

## 1. Notation and relaxed admissible set

Write `Y_1 = 1-s`, `P_0 = 1`, and, for `i=1,...,N`,

    P_i = P_{i-1}(1-a_i),       W_i = a_i Y_i,
    S_i = sum_{l<i} W_l,        R = S_{N+1},       q = P_N.

The profits satisfy `Y_1 >= Y_2 >= ... >= Y_N > 0`, and `0 < a_i < 1`.
Define

    m = 1/q - 1 - R + w,        A = 1-w/s,
    U_i = 1-P_{i-1}Y_i,         H_i = U_i-w,
    D_i = 1-Y_i+S_i-w,          z_i = T A U_i/m,
    kappa(t) = 2(1-t^(-1/2)).

The original score is

    beta_i = [T D_i-m+T w max(0,z_i-t) kappa(t)/t] / H_i,
    F = q sum_i W_i beta_i.

Following the requested rewrite, I relax `b <= s` to `b=s`. The resulting
outer constraints used here are

    0 < w < s < 1,  0 < q < 1,  m > 0,  t >= 1,
    q(1-w/s) > 69/200,
    m < T(s-w),
    1/q >= (T+1)/T,
    1/q <= (T+1)R,
    t <= T A s/m = T(s-w)/m.

These are relaxations of the inherited constraints: for example,
`Q=1-w/b <= 1-w/s` when `b<=s`, and `T(b-w) <= T(s-w)`. Thus a proof on this
larger set would suffice. No such full-set proof is claimed here.

## 2. Beta rewrite and low charge: proved

Define

    e = T^2 w kappa A/(m t),
    d = m+T w kappa-e w,
    h(P,Y) = 1/(1-w-PY).

The requested expression is

    beta_i = T+e+[T(S_i-Y_i(1-P_{i-1}))-d] h(P_{i-1},Y_i).  (1)

### 2.1 Exact identity

On the branch `z_i >= t`, put `P=P_{i-1}`, `Y=Y_i`, `S=S_i`, `U=U_i`, and
`H=U-w`. Since `T w z_i kappa/t = eU`, the original numerator is

    T D_i-m-T w kappa+eU.                                      (2)

The numerator of (1) is

    (T+e)H+T(S-Y(1-P))-d.

Now

    T H+T(S-Y(1-P)) = T(1-w-PY+S-Y+PY) = T D_i,

and

    eH-d = e(U-w)-(m+T w kappa-e w) = eU-m-T w kappa.

This is exactly (2), so (1) holds identically on the low-charge branch.

### 2.2 Why that branch always applies

Because `P_{i-1} <= 1` and `Y_i <= Y_1=1-s`,

    U_i = 1-P_{i-1}Y_i >= 1-Y_1 = s.

The outer constraint `t <= T A s/m` therefore gives

    z_i = T A U_i/m >= T A s/m >= t.

Also `H_i >= s-w > 0`. Hence the positive part is unnecessary on the relaxed
admissible set. At `t=1`, `kappa=e=0` and `d=m`; (1) remains valid even if
`z_i-t` is negative, because the original positive part is multiplied by
`kappa=0`.

[verify_identity.py](verify_identity.py) supplements the algebra with exact
`Fraction` arithmetic. The recorded run had exit code 0, 405 identity cases
(including 81 with `t=1`), and one additional `t=1, kappa=0` positive-part
extension case. The rational tests are checks, not a substitute for the
algebraic proof above.

## 3. Outer reductions: proved

### 3.1 Monotonicity in m

On the admissible low-charge branch, put `C=T^2 w kappa A/t >= 0`. Then

    beta_i = T D_i/H_i-m/H_i-T w kappa/H_i+C U_i/(m H_i).

Only the second and last terms depend on `m`, so

    d beta_i/dm = -1/H_i-C U_i/(m^2 H_i) < 0.

Since `q W_i >= 0`, `F` is nonincreasing in `m` at fixed `q,w,t,s` and a fixed
inner path, when `m` is treated as an independent reward parameter and the
terminal relation for `R` is relaxed. Using a proved lower endpoint for `m` in
every reward therefore gives an upper bound on that relaxed DP. This is the
monotonicity used by `reward_lower()` in `dp.hpp`.

### 3.2 AM-GM lower bound for m

For fixed `q=product_i(1-a_i)`, AM-GM gives

    sum_i(1-a_i) >= N q^(1/N),
    sum_i a_i <= N(1-q^(1/N)).

Since `Y_i <= Y_1=1-s`,

    R = sum_i a_iY_i <= (1-s) N(1-q^(1/N)).

Consequently

    m = 1/q-1+w-R
      >= 1/q-1+w-(1-s)N(1-q^(1/N)).                           (3)

This is the initial single `m` slice. No terminal condition on `R` is needed
for that relaxation. If `m` is split, the exact relation

    R = 1/q-1+w-m

permits the necessary terminal filter `R >= 1/q-1+w-m_hi` (with interval
endpoints handled outward in the code).

### 3.3 A bounded root box

Let

    f(q) = 1/q-1-N(1-q^(1/N)).

From (3), `m >= f(q)` because `w>=0` and `s>=0`. For `0<q<1`,

    f'(q) = q^(-2)(q^(1+1/N)-1) < 0.

Also `1/q >= (T+1)/T` implies `q <= T/(T+1)`. Hence

    m >= f(T/(T+1)) =: f_min > 0.

The remaining root bounds follow directly:

* `m < T(s-w) < T`;
* `s > w+m/T >= f_min/T`;
* `t <= T(s-w)/m <= T/f_min`;
* `q > 69/200` from `q(1-w/s)>69/200` and `1-w/s<=1`;
* `q <= T/(T+1)` as above;
* `0<w<s<1`.

The directed-rounded root output in `results.json` is

| coordinate | closed outward box used by the program |
|---|---|
| `s` | `[0.005592455872259339, 1]` |
| `w` | `[0, 1]` |
| `t` | `[1, 178.81231838777165]` |
| `q` | `[0.3449999999999999, 0.8175668526268559]` |
| `m` | `[0.025062367293295355, 4.481460000000002]` |

with `global_fmin = 0.025062367293295355`. Closed endpoints are harmless
supersets. Thus small `s` has a positive lower bound, `w=0` and `t=1` are
included, and both `q` ends are covered. The constructor clamps an outward
expansion below `t=1` back to 1, explicitly exercising `kappa=0`.

The named necessary conditions used for pruning are precisely
`m<T(s-w)`, `q(1-w/s)>69/200`, `1/q >= (T+1)/T`,
`1/q <= (T+1)R`, `t <= T(s-w)/m`, and (3). Their interval implementations are
conservative comparisons; a box is split rather than pruned when the DP safety
checks are inconclusive. The cover nevertheless remains experimental because
its DP bound is not certified.

## 4. DP state, monotonicity, and telescoping

This section proves the mathematical reductions. It does **not** certify the
current discretized implementation; section 6 states the remaining proof gap.

### 4.1 State and reward

Before stage `i`, use `(P,S,C)=(P_{i-1},S_i,Y_{i-1})`, with `C=Y_1` initially.
For a control `a=a_i` and `Y=Y_i`, set `P'=P(1-a)`. The immediate contribution
to `F` is

    r_i = q aY [T+e+(T(S-Y(1-P))-d)/(1-w-PY)].                 (4)

The next state is `(P',S+aY,Y)`.

Define the additional coordinate

    X = S+Y_1 log P.

Its update is

    X' = X+aY+Y_1 log(1-a).

For `Y<=Y_1` and `0<a<1`,

    aY+Y_1 log(1-a) <= Y_1(a+log(1-a)) <= 0.

The initial `X` is zero, so every ordered path has `X<=0`. Also `S>=0` and
`P>=q` give `X>=Y_1 log q`. Near `Y=Y_1`, the update is

    aY+Y_1 log(1-a) = a(Y-Y_1)-Y_1(a^2/2+a^3/3+...),

which motivates the fine X grid; this expansion is not itself a rounding
proof.

### 4.2 Monotonicity used for upward rounding

At fixed `P,a,Y`, differentiation of (4) gives

    dr_i/dX = dr_i/dS = q aY T/(1-w-PY) >= 0.

The X update does not depend on the old X. Backward induction therefore shows
that the continuation value is nondecreasing in `S`, equivalently in `X` at
fixed `P`.

The value is also nondecreasing in the profit cap `C`: increasing `C` only
expands the feasible set of ordered continuations. Consequently an upper DP
may round actual X and cap values **up** to grid nodes. P is different: its
cell changes both the reward and the continuation, so it needs closed cells.
The implementation chooses those cells uniformly in `log(1-w-PY_1)`.

The cap grid starts with ratios

    1, .99, .98, .96, .92, .85, .7, .5, 0

relative to `Y_1`, with optional refinement. If the old cap rounds to node
`ic`, every ordered next profit rounds to a node `c2<=ic`; retaining this
order is essential for the intended tight bound. The first profit is the outer
`Y_1` interval, not a free cap control. Dropping the order would be a looser
relaxation and is not used.

### 4.3 Telescoping potentials

For **any** functions `L_i(P)`, with `L_N=0`, replace the stage reward by

    r~_i(P,P') = r_i(P,P')+L_i(P')-L_{i-1}(P).

Along every path,

    sum_i r~_i = F-L_0(1).

Thus the residual DP computes an upper bound for `F-L_0(1)`, and adding the
known constant `L_0(1)` bounds `F`. Correctness does not depend on choosing
`L_i` close to the floating continuation value; that choice only affects
tightness.

For an inner rectangle, the intended rigorous stage bound uses an enclosed
gradient and the mean-value theorem,

    f(u) <= f(u_0)+G (u-u_0),

or an enclosed Hessian and a second-order Taylor remainder. Every operation is
rounded outward. For fixed `P,Y`, the modified reward is affine in `a` (and,
in the direct parametrization, in `P'`), so its maximum over a control
interval can be bounded by the two endpoints. These are valid mathematical
tools only when the rectangle contains every actual transition and the same
potential segment is used consistently.

## 5. Floating stage (a): completed numerically

[float_search.py](float_search.py) found a floating feasible point with

    F = 0.9740438546731555,
    s = 0.08639069675382538,
    w = 0.002665042530769867,
    t = 1.626195939224667,
    q = 0.5943165401508038,
    m = 0.23073060282004454.

This is numerical evidence, not a proof of feasibility or optimality. At that
point, the floating DP with `np=nx=16`, `cap_refine=1`, and `y_sub=1` returned

    0.9720483374544273,

with 357,926 floating transition nodes and 12,241 states. Its relative
difference from 0.97404 is `0.0020447441024728998`, approximately 0.2045%, so
it meets the requested 0.5% calibration tolerance. The command exited 0.

## 6. Why stage (b) is not certified

### 6.1 The majorant proof gap

The mode `point-state-majorant-pl` in `dp.hpp` does the following:

1. It evaluates left and right source-P endpoints with
   `fixed_source_p=p[ip]` and `fixed_source_p=p[ip+1]`. Each call regenerates
   transitions, so the two endpoints can have different target cells and
   different `(a,Y)` hulls.
2. It computes a Hessian padding on the full source cell and adds it to those
   endpoint values.
3. The Hessian diagnostic varies P but fixes `a` or `P'` at endpoints; it does
   not prove coverage of interior transitions whose target P cell, rounded X
   node, or cap node changes inside the source cell.

Therefore the endpoint maximum plus padding is not proved to dominate the
Bellman value at interior P. Finer grids and random tests do not repair that
logical gap. All numbers from this mode, including values below 1 at two
boundary points, are consequently diagnostic only.

The residual `point` mode has a simpler telescoping derivation, but its closed
subdivision and rounded-reachability coverage have not been independently
audited to certificate standard. Its outputs are also labeled experimental.
No rigorous random-dominance requirement can be met until one of these DP
bounds is first proved.

### 6.2 Experimental majorant grid table

Every row used the floating maximiser above and exited 1 because its reported
bound was at least 1. `nodes` is the program's `rigorous_nodes` counter; the
name does not make the bound rigorous.

| np | nx | cap refine | y sub | reported bound | floating nodes | nodes | states |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 8 | 8 | 1 | 1 | 1.1259504911416225 | 48,463 | 5,363 | 3,241 |
| 16 | 16 | 1 | 1 | 1.0603963335456241 | 357,926 | 20,939 | 12,241 |
| 32 | 32 | 1 | 1 | 1.0471018208297185 | 2,736,047 | 96,236 | 47,521 |
| 32 | 32 | 2 | 2 | 1.0309254016170841 | 20,623,062 | 763,662 | 89,761 |
| 64 | 64 | 1 | 1 | 1.0418208230232444 | 21,360,764 | 525,800 | 187,201 |
| 64 | 64 | 2 | 2 | 1.0265274989622268 | 160,999,899 | 4,288,074 | 353,601 |

The best reported value is still `1.0265274989622268 > 1`. The 64 by 64,
cap-refined run is the dominant timing cost (about 106 seconds in the recorded
full run). Exact per-command timings are in `results.json`.

### 6.3 Experimental residual grid table and loss backtrace

| np=nx | reported residual bound | floating nodes | residual nodes | states | exit |
|---:|---:|---:|---:|---:|---:|
| 8 | 2.1859270861581974 | 48,463 | 55,389 | 3,241 | 1 |
| 16 | 1.4936506274425569 | 357,926 | 345,752 | 12,241 | 1 |
| 32 | 1.1830398571110916 | 2,736,047 | 2,345,893 | 47,521 | 1 |
| 64 | 1.0749959942126170 | 21,360,764 | 16,798,745 | 187,201 | 1 |

[loss_path.cpp](loss_path.cpp) backtracks the 8 by 8 residual calculation. It
reports

    root residual = 1.1511262893644187,
    L_0(1)        = 1.0348007967937773,
    total         = 2.1859270861581965.

The detailed path is:

| stage | source `(P cell,X,cap)` | target `(P cell,X,cap)` | modified-reward upper | next residual upper |
|---:|---|---|---:|---:|
| 1 | `(7,8,8)` | `(2,8,8)` | 0.032805521273943414 | 1.1183207680904752 |
| 2 | `(2,8,8)` | `(0,8,8)` | 0.23253653175788527 | 0.8857842363325897 |
| 3 | `(0,8,8)` | `(0,8,8)` | 0.20154714976930563 | 0.6842370865632840 |
| 4 | `(0,8,8)` | `(0,8,8)` | 0.20154714976930568 | 0.4826899367939782 |
| 5 | `(0,8,8)` | `(0,8,8)` | 0.20154714976930554 | 0.2811427870246726 |
| 6 | `(0,8,8)` | `(0,8,8)` | 0.28114278702467255 | 0 |

Thus the immediate numerical loss is the repeated source-equals-target P-cell
self-loop at `(X,cap)=(8,8)` in stages 3--5, followed by the stage-6 terminal
cell majorant. This is the exact term exposed by the diagnostic backtrace; it
is not a proof that a different, valid DP must incur the same loss.

### 6.4 Direct interval boxes: the proved F < 1 results

[direct_point.cpp](direct_point.cpp) evaluates the original formula with
one-ulp outward intervals. It checks every admissibility constraint on the
whole box, ordered profits, positive denominators, and the original `b<=s`
constraints before accepting a box. The recorded command exited 0 for all
three rows:

| relative half-width `eps` | rigorous interval for F | exit |
|---:|---|---:|
| `1e-4` | `[0.9698256749352182, 0.9730261816252431]` | 0 |
| `1e-5` | `[0.9712647667304461, 0.9715848172387808]` | 0 |
| `1e-6` | `[0.9714087780963151, 0.9714407831470119]` | 0 |

These prove `F<1` only on those three explicit boxes. They do not prove a DP
bound, a neighborhood cover, or the full case. For comparison, the
experimental boundary-majorant values `0.9868600370555721` at `(t,m)=(1.05,.32)`
and `0.9991349004067682` at `(1,.30)` are **not** included as proved results.

### 6.5 Random diagnostics

| run | paths | outer boxes | failures | minimum slack | maximum direct F | DP+reach nodes | exit |
|---|---:|---:|---:|---:|---:|---:|---:|
| broad, seed 20261222 | 1,000 | 20 | 0 | 0.11736421481329651 | 0.8717738927932881 | 827,876 | 0 |
| near, seed 20261223 | 1,000 | 34 | 0 | 0.22460163815207745 | 0.9740438546731671 | 1,380,038 | 0 |

These comparisons do not prove that a certified bound dominates every path in
a full outer box: the comparison uses the experimental majorant. They are
useful bug-finding diagnostics only, and do not satisfy the requested
certified-DP random check.

## 7. Timing and outer cover: incomplete

The build of all five C++ programs exited 0 with

    clang++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math -DDIRECTED_REPLAY

The full Python orchestrator also exited 0; that means it finished recording
runs, **not** that verification passed. Individual exit codes are preserved in
`results.json`.

The root was split into four closed `s` shards. Each was run with `np=nx=6`
and a 50-node budget:

| shard | exit | visited | pruned | below 1 (experimental) | unresolved | budget exhausted | DP nodes | reach nodes |
|---:|---:|---:|---:|---:|---:|---|---:|---:|
| 0 | 2 | 51 | 12 | 0 | 0 | yes | 104,750 | 1,205,853 |
| 1 | 2 | 51 | 12 | 0 | 0 | yes | 144,493 | 1,658,630 |
| 2 | 2 | 51 | 6 | 10 | 0 | yes | 180,128 | 2,093,400 |
| 3 | 2 | 51 | 19 | 1 | 0 | yes | 139,680 | 1,517,760 |
| **total** | | **204** | **49** | **11** | **0** | **all** | **569,051** | **6,475,643** |

`unresolved=0` does not mean coverage: every shard stopped on its budget with
unvisited work. The cover driver returns 2 on budget exhaustion and 3 on a
fatal unresolved box. No complete or estimated-finite outer-box count can be
inferred from these runs. In particular, the 11 experimental below-1 counters
are not certified boxes.

## 8. Reproduction

From this directory:

    ./run.sh --full-table --cover-nodes 50 --output results.json

The script sets OpenMP/OpenBLAS/MKL/NUMEXPR thread counts to 1, builds in a
temporary directory, and leaves no binaries in the repository. Python is
invoked as `uv run --python 3.12 python -B`; NumPy and SciPy are supplied only
to the floating search by `uv`.

A shorter run without the outer cover is

    ./run.sh --skip-cover --output results-quick.json

Useful individual commands are:

    uv run --python 3.12 python -B verify_identity.py

    clang++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math -DDIRECTED_REPLAY \
      direct_point.cpp -o /tmp/self-bound-dp-direct
    /tmp/self-bound-dp-direct 0.0001 0.00001 0.000001

    clang++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math -DDIRECTED_REPLAY \
      verify.cpp -o /tmp/self-bound-dp-verify
    /tmp/self-bound-dp-verify root

The exact floating, grid, random, loss-path, and four cover commands, including
all outer endpoints and exit codes, are recorded under `commands` in
[results.json](results.json). `<tmp>` in those records denotes the temporary
build directory.

## 9. Files

| file | purpose |
|---|---|
| [interval.hpp](interval.hpp) | directed one-ulp intervals and first/second-order AD |
| [dp.hpp](dp.hpp) | experimental floating/residual/majorant DP implementation |
| [verify.cpp](verify.cpp) | DP command-line driver; output is not a certificate |
| [float_search.py](float_search.py) | floating maximiser, numerical evidence only |
| [verify_identity.py](verify_identity.py) | exact rational identity checks |
| [direct_point.cpp](direct_point.cpp) | rigorous explicit-box interval checks |
| [random_check.cpp](random_check.cpp) | random diagnostics against the experimental majorant |
| [cover.cpp](cover.cpp) | incomplete experimental outer-cover driver |
| [loss_path.cpp](loss_path.cpp) | residual loss backtrace |
| [run.py](run.py), [run.sh](run.sh) | temporary-build reproduction and result capture |
| [results.json](results.json) | commands, exit codes, node counts, timings, and proof status |

## 10. What remains necessary

A complete certificate still requires:

1. a proved closed-transition hull and rounded-state coverage argument for the
   residual DP, or a repair of the majorant's interior-source-cell coverage;
2. a resulting rigorous bound below 1 on a tiny outer box at the maximiser;
3. at least 1,000 random feasible paths dominated by that **certified** bound;
4. a closed outer cover with every unresolved box handled and no budget stop
   silently treated as completion.

Until those steps are done, the full inequality `F < 1` for `k=9, j=2` remains
unproved by this directory.
