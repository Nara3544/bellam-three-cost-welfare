# Directed cover of the order dual: exactly two inactive ranks at nine costs

**Result.** For k=9, j=2 and T=448146/100000 the right side of
[self-bound (3)](../self-bound/README.md) is below 1 on the whole admissible
set. By self-bound §2, a nine-cost attaining seller cannot have exactly two
inactive positive ranks.

**Status.** Computer-assisted, and conditional on the inherited inputs of
self-bound §1 (attainment with high equality at K<T, the block alignment, the
low-cost AM-GM bound) and of §1.1 (the K+1 cap, BLOCK_TRANSFER). The cover below passed twice with the same counts;
[results-k9.json](results-k9.json) records the final source. AI audits of the
[mathematics](../order-dual-cover-audit/README.md) and the
[program](../order-dual-cover-code-audit/README.md) found no error in the
proof. There is no external peer review. The consequence for γ_9 is in the
[composition note](../../nine-lab/composition/README.md).

## 1. What is bounded

Notation of [order-dual](../order-dual/README.md): N=k−3, F is the right side of
[self-bound (3)](../self-bound/README.md) for one t, with b relaxed to s. On
the admissible set z_i≥t, so F has no positive part. Put θ=t^{−1/2}. Then
φ_i(t)=2(z_iθ²−1)(1−θ), and with outer coordinates

    s,   ω=w/s,   λ=−log q,   μ=m−m_low,   θ,
    m_low=1/q−1+w−(1−s)N(1−q^{1/N}),

every quantity is smooth. The conditions used are proved in §1.1 for every
attaining seller with j=2:

    q(1−ω)>69/200,  m<Ts(1−ω),  1/q≥(T+1)/T,  1/q≤(T+1)R,  θ²Ts(1−ω)≥m,  μ≥0.

They give q≤T/(T+1), hence m≥m_low>0.025 and s>0.0055 (see
[self-bound-dp](../self-bound-dp/README.md) §3.3), λ∈[0.2,1.07], ω<0.59 and
μ<T<4.5. So the admissible set lies in the root box
s∈[.005,1], ω∈[0,.59], λ∈[.2,1.07], μ∈[0,4.5], θ∈[0,1].

### 1.1 Why the conditions hold

Self-bound §3 only states a search domain, so here are the reasons. Let b=c_j be
the largest inactive cost and Q=f₀/q. Masses p_ℓ are in q units and sum to
1−Q over the positive inactive ranks.

- **b≤s and m<T(s−w)=Ts(1−ω).** Both are in
  [general-inactive-transfer](../../nine-lab/general-inactive-transfer/README.md)
  §1: the inactive ranks end at a block boundary, and a positive score at s
  needs E(s)=q(s−w)>M/K. With m≤M/q and K<T this gives m<T(s−w).
- **q(1−ω)>69/200.** w=Σp_ℓc_ℓ≤(1−Q)b, so f₀=qQ≤q(1−w/b)≤q(1−w/s). And
  f₀>69/200 for every attaining seller with an inactive rank and k≥8, by
  [BLOCK_TRANSFER](../../wave3/teamB_localization/BLOCK_TRANSFER.md)
  (its zero-cost mass q is f₀ here).
- **1/q≤(T+1)R.** The score at each live cutoff is at most K+1, because
  γ_9<γ_8. High equality gives 1≤(K+1)Σ_live f_{j+i}(1−c_{j+i}), and
  f_{j+i}(1−c_{j+i})≤qa_iY_i.
- **1/q≥(T+1)/T.** 1/q−1=Σa_i/P_i≥Σa_iY_i=R. With 1/q≤(K+1)R this gives
  1/q≥(K+1)/K>(T+1)/T.
- **1≤t≤T(s−w)/m.** In self-bound (3) t runs over TAc_ℓ/m for inactive c_ℓ≤b≤s,
  and TAs/m=T(s−w)/m. A value t<1 has zero charge, as has t=1, which is
  allowed since T(s−w)/m>1.
- **μ≥0.** AM-GM on the live hazards gives R≤(1−s)N(1−q^{1/N}).

Path coordinates are π_i=−log(P_i)/λ (so π_0=0 and π_N=1 exactly) and
η_i=Y_i/(1−s), with 1=η_1≥…≥η_N>0. With S_i replaced by its AM-GM bound, stage
i of order-dual §2 has the reward, including the multiplier term,

    ρ_i(o;π,π′,η)=a·G_i(o;π,η),   a=1−e^{−λ(π′−π)}.

## 2. Interpolated value functions

Fix an outer box B, a multiplier ν≥0, a π-grid containing 0 and 1, and an
η-grid containing 0 and 1. For each of the 32 corners c of B let V_i^c be
defined on grid nodes by

    V_{N+1}^c=0,   V_i^c(π,C)=max_{η≤C, π′} [ρ_i(c;π,π′,η)+e_i(π,π′,η)+V_{i+1}^c(π′,η)],

where π′ runs over the nodes not more than one step below π (only π′=1 for
i=N). Extend V_i multilinearly in (o,π,C). It is nondecreasing in C.

**Lemma.** Let Q be a product cell with side lengths h_k and f a C² function.
Then on Q

    f ≤ (multilinear interpolant of its vertex values) + Σ_k (h_k²/8) sup_Q(−∂_k²f)₊.

*Proof.* Apply the one-variable bound in the first coordinate, then interpolate
the remaining coordinates. Interpolation is an average, so it preserves the
later one-variable bounds. ∎

Let e_i at a node be at least the remainder Σ_k(h_k²/8)sup(−∂_k²ρ_i)₊ of every
adjacent cell, where k runs over all outer and path coordinates. In a cell the
function

    g=ρ_i(o;π,π′,η)+V_{i+1}(o,π′,η)−V_i(o,π,η)

has the same second derivatives −∂_k² as ρ_i, because each V is linear in each
coordinate separately. At the vertices g≤−e_i by the definition of V_i^c. The
cells that meet π′≥π have vertices with π′ at most one step below π, and these
are included. The Lemma gives g≤0 on the whole cell. Since V_i is nondecreasing
in C, induction along any admissible path gives, for every o in B,

    F ≤ W(o) − νR(o),   R(o)=(1−s)N(1−e^{−λ/N})−μ,

with W the first-stage value (π=0, η=1). The same argument bounds W by the
multilinear interpolant of its corner values. Also −νR is convex in λ and
linear in each other coordinate, so it needs no remainder. Therefore

    **F ≤ max over the 32 corners c of [W^c − νR(c)]   on all of B.**

The corners need not be admissible. ν is chosen by a floating search, and any
ν≥0 is valid.

## 3. Program

[cover.cpp](cover.cpp) evaluates G_i, its first two derivatives in one
coordinate at a time (interval jets) and the closed-form derivatives of a. The
remainder is summed for each cell and maximised over adjacent cells. IEEE binary64, round to
nearest; each interval operation is widened by 4.5e−16 relative plus 1e−290.
The exponential is a degree-10 Taylor polynomial at x/64 with a remainder term
and six squarings, so no library exp enters a decision. A reciprocal is
refused outside [1e−12,1e12], which excludes infinities and NaN. `pow` only places grid
nodes. The node program uses ordinary additions with a pad of 1e−11 per stage,
and all magnitudes are checked below 10³.

An outer box is accepted if the bound is below 1, or if one of the conditions
in §1 fails on the whole box. Closed end slices on which a condition fails are
cut off first. Otherwise the box is bisected and both closed halves are kept.
The program exits 0 only if no box is left; a time or depth limit exits 1.

| s slab | inadmissible | accepted | splits | depth | largest bound |
|---|---:|---:|---:|---:|---:|
| .005–.009 | 4 | 1 | 4 | 4 | 0.968615 |
| .009–.016 | 62 | 747 | 808 | 22 | 0.989635 |
| .016–.028 | 111 | 1990 | 2100 | 21 | 0.999740 |
| .028–.05 | 146 | 2959 | 3104 | 20 | 0.999985 |
| .05–.09 | 207 | 2705 | 2911 | 21 | 0.999988 |
| .09–.16 | 128 | 2085 | 2212 | 18 | 0.999998 |
| .16–.28 | 42 | 1153 | 1194 | 18 | 0.999984 |
| .28–.5 | 18 | 243 | 260 | 13 | 0.999260 |
| .5–1 | 1 | 0 | 0 | 0 | |

The largest bounds are close to 1 because a box is accepted as soon as its
bound is below 1. They do not show how small F is. The box s∈[.054,.062],
ω∈[0,.02], λ∈[.5,.55], μ∈[0,.03], θ∈[.9,1], which contains the worst point of
the dual found by floating search, has the bound 0.99213 in one piece.

## 4. Reproduce

    python3 run.py            # builds in a temporary directory, 7 processes

[check.py](check.py) compares certified boxes with random admissible paths
evaluated from the original formula (true S_i and m), and checks that a larger
cap (4.7) breaks the certificate of a critical box. These are tests of the
program, not part of the proof. [unit.py](unit.py) with [unit.cpp](unit.cpp)
compares the interval derivatives with 50-digit values. [rem.py](rem.py)
with [rem.cpp](rem.cpp) checks the remainder table itself against sampled
second derivatives in all eight coordinates. The
[code audit](../order-dual-cover-code-audit/README.md) injected three faults
that lower the bound. check.py misses all three, because random paths stay near
0.93. rem.py detects all three.

    clang++ -std=c++17 -O2 -ffp-contract=off -fno-fast-math -pthread rem.cpp -o REM_BINARY
    uv run --no-project --python 3.12 --with mpmath python -B rem.py REM_BINARY 60 1
