# Comparing all insertions of the first cost

Under RECORD_PRICE the first cost satisfies c<3/25.
Use its notation with b=h/c, 0<b<1. Put r=1−√b.

## Frozen suffix with a free first hazard

On the fixed-R path in INACTIVE_STATIONARY let the new hazard
be p∈[0,u]. The root has weight one and coordinate ℓ=1.
For every suffix parent (including the root), define

    φ_d(s)=s(1−d/(1−s)) for 0≤s<1−d, and zero otherwise.

Here d is the new normalized mean divided by KR. In changing
u to p, both normalized mean and target fall by
D=RC(u−p)/(Q(1−p)), so d=b−D/(KR)>0. Suffix weights and
normalized denominators stay fixed. A first child at this parent
has gain pℓ and normalized cutoff R−pℓ before clipping.
Its contribution is KR φ_d(pℓ/R). This includes the zero-gain
case and permits ignoring nonpositive leaves. At p=0 the first
mass is deleted and the retained suffix arguments still work,
since reserves at or above the transformed c have the original
acceptances under conjugation. Thus the necessary comparison is

    Σ_suffix w φ_b(uℓ/R) ≥ D(1+Hs)/(KR)
                            + Σ_suffix w φ_d(pℓ/R).

Indeed the normalized lower certificate minus target is zero at
u and nonpositive at p. Its non-leaf terms increase by D(1+Hs)
as in INACTIVE_REENTRY. The endpoint p=0 is not used below.

## An active alternative

Choose p=Rr. This lies strictly between zero and u since
R(1−b)<17u/20. The new root first leaf is positive.
We have φ_b(s)≤r² by completing the square, with equality
at r. Also φ_d(rℓ)≥φ_b(rℓ)≥r²ℓ by 0≤ℓ≤1. The original
root contribution vanishes. Dividing by r² gives

    Hs ≥ 1+e+λ(1+Hs),     λ=C(u−Rr)/(KQ(1−Rr)r²).

In particular Hs>1. With w₀=F*RC/(KQ²) from RECORD_PRICE,
e≥w₀(1+Hs), so λ+w₀<1 and

    Hs ≥ (1+λ+w₀)/(1−λ−w₀).

## Exact test

Run python3 -B verify_reinsert.py: PASS 387. The initial
c interval is [3/25,31/200] by RECORD_PRICE. The same
tests as verify_price.py are used with five refinement rounds.
The code takes r_upper=1−floor(10⁶√b_lower)/10⁶ by integer
square root of floor(10¹² b_lower). The cost variable bounds
λ below by replacing 1−Rr in its denominator by one and
using upper R,r in the subtracted product. The first e bound
before the loop need not be refreshed after increasing Hs
since the old upper bound remains valid. All subdivisions
are exact and unresolved boxes abort.
