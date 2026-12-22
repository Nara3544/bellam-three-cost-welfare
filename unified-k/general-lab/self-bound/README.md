# A self-referential score bound for two or more inactive ranks

**Status.** The bound in section 2 is derived below, conditional on the
inherited inputs in section 1. The values in section 3 are floating-point
maxima. They are **not** a certified cover, so no case is excluded yet.
A separate [AI audit](../self-bound-audit/README.md) re-derived (1)-(3) and
found no gap, conditional on the block alignment and the low-cost AM-GM bound.

## 1. Setting

Notation is that of
[general-inactive-transfer](../../nine-lab/general-inactive-transfer/README.md)
§1. The first j≥1 positive ranks are inactive and N=k−1−j are live. We use
q=F(c_j), low masses p_ℓ (in q units), w=Σp_ℓc_ℓ, s=θ_{j+1}(1), A=1−w/s, the
aligned hazards a_i and profits 1−s=Y_1≥…≥Y_N, P_i, W_i=a_iY_i, S_i, m′,

    U_i=1−P_{i−1}Y_i,   D_i=1−Y_i+S_i−w,   G_i=D_i−U_i+w ≥ 0.

Inherited: attainment with high equality at K<T, the block alignment, and the
low-cost AM–GM bound n_K(c_ℓ) ≤ κ_ℓ = T j(1−t_ℓ^{−1/j})₊ with t_ℓ=T A c_ℓ/m′.

## 2. The bound

**Child scores.** Fix a live target i and let N_i=n_K(θ_{j+i}(1))>0. Take any
argument v≤θ_{j+i}(1). A child cutoff satisfies θ_ℓ(v)<v, and n_K is
nondecreasing, so every child score is at most N_i. A low child also satisfies
θ_ℓ(v)<c_ℓ, so its score is at most min(κ_ℓ,N_i).

**Alignment.** Use coefficient zero at cost 0, min(κ_ℓ,N_i) at low costs and
N_i at live costs. They are ordered, so the raw comparison

    X(v) = [Σ_low g_ℓ min(κ_ℓ,N_i) + N_i Σ_live g_r − M]/E(v)

is nondecreasing in v. Lowering a live cost changes X at rate
f_r(N_i+1−X)/E ≥ 0 because X≤N_i. Move to v=U_i and to the aligned costs.
With D_i−G_i=U_i−w>0 this gives, after solving for N_i,

    N_i (U_i−w) ≤ K D_i − m′ + low_i.                         (1)

**Low charge.** Put z_i=T A U_i/m′ and λ_ℓ=p_ℓc_ℓ/w, so Σλ_ℓ=1. At U_i every
low cost is present and U_i/c_ℓ=z_i/t_ℓ. Hence, exactly,

    Σ_low p_ℓ(U_i−c_ℓ)κ_ℓ = T w Σ_ℓ λ_ℓ φ_i(t_ℓ),
    φ_i(t) = (z_i−t)(1/t) j(1−t^{−1/j})₊.                     (2)

The older charge η_j T w(z_i−1) follows by replacing z_i−t with z_i−1. Keeping
the factor is the first gain. The second is that λ does not depend on i.

**Sum.** Since f_{j+i}(1−c_{j+i}) ≤ qW_i and D_i ≥ U_i−w, for K≤T

    S_high(K) + (T−K) q Σ W_i ≤ max_t q Σ_i W_i β_i(t),
    β_i(t) = [T D_i − m′ + T w φ_i(t)]/(U_i−w).               (3)

Here t runs over {t_ℓ}, so t ≤ T A c_j/m′. The right side is linear in λ, so a
single t is the worst case. Do not clip β_i at T+1 inside (3): that would
destroy the linearity. For a bound free of j use j(1−t^{−1/j}) ≤ log t.

If the right side of (3) is at most 1 on the admissible set and K<T, then
S_high(K)=1 is impossible and that (k,j) is excluded.

**A false shortcut.** Child scores are not bounded by the root scores of their
own rank. θ_r(v) decreases in v on a segment, so θ_r(v) can exceed θ_r(1). A
recursion β_i(β_1,…,β_{i−1}) built on that claim fails on actual sellers. The
verifier counts sellers where θ_r(v)>θ_r(1) at a root cutoff v.

## 3. Numerical maxima of (3)

[search.py](search.py) maximises (3) over all live hazards and nonincreasing
profits subject to Y_1≤1−c_j, w≤(1−Q)c_j, m′<TQc_j, f₀>69/200,
C≥(T+1)/T and C≤(T+1)ΣW. No lower bound on 1−Q is used.

| k | T | j=2 | j=3 |
|---|---:|---:|---:|
| 9 | 4.48146 | 0.97404 | 0.94166 |
| 10 | 4.433 | 0.98600 | 0.96037 |
| 11 | 4.396 | 0.99594 | 0.97503 |
| 12 | 4.364 | 1.00115 | 0.98624 |
| 13 | 4.337 | | 0.99493 |

In these runs the best profits are equal up to optimiser error. For
comparison, the inherited majorant B(T₁,2) reaches about 1.00176 at k=9.

At k=9 only j=2 is needed: j≥3 is already excluded by the inherited transfers
in [nine-lab](../../nine-lab/README.md). The order of the profits matters. If
Y_2,…,Y_N may take any value in (0,1−s], the k=9, j=2 maximum rises to about
0.9943; if m′ is also replaced by its AM-GM lower bound it reaches 1.0003.

This suggests, but does not prove, that a cover of (3) would exclude every
j≥2 at k=9, 10, 11. With [single-all](../single-all/README.md) that would leave
no inactive rank there. At k=12 the case j=2 needs a slightly better bound.

## 4. Reproduce

    python3 -B verify_bound.py 1      # seeds 1-6 used; exact scores, 40 sellers each
    python3 -B search.py 9 2          # needs numpy and scipy; about 35 s
