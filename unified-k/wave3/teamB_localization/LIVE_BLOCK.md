# Bounds using just the live high branches

Take an attaining seller as in TERMINAL_GLOBAL, k≥8. No activation
or ordering hypothesis is imposed. Write l for the last inactive
high rank (zero if none), F=F_l, Q=q/F, C=1/F,
μ=Σ_{i≤l} fᵢ cᵢ/F, z=Σ_{i>l} fᵢ(1−cᵢ)/F, d=M/F=C−1−z+μ.
Let U=θ_m(1), D=E(U)/F, and use H from TERMINAL_GLOBAL.

If l>0 put h=M/(qK). Then h<c₁ by INACTIVE_TRANSFER.
Consequently the inactive ranks form exactly the first high
record block: a reserve c₁ yields positive envelope score, and
at c₁ the smallest maximizing cost index l' has all ranks through
l' covered, with every higher rank missed. Below c₁ only the
zero-cost group can displace this bid, hence all these first
l' cutoffs coincide. Thus l=l'. In particular c_l is a high
contact. At reserve c_l it still wins, so every live high bid
profit divided by F is at most 1−c_l. With a=Σ_{i>l} fᵢ/Fᵢ,

    C≥exp(a),  z≤(1−c_l)a,  C≤(K+1)z,
    (1−Q)h≤μ≤(1−Q)c_l,   d<KQ c₁.

The last inequality is for l>0 only. The first three also hold
for l=0 since θ₁(1)>0 then. In particular 1−c_l≥exp(1)/(K+1).

## Two moment bounds

Write L_v=E(v)/F and g_vi=fᵢ(v−cᵢ)₊/F. Every selected
nonroot value v is positive and at most U. The following hold:

    C+dH ≤ K D z/(Q U),                                       (1)
    C ≤ K D H − d Q U H²/z.                                   (2)

Indeed Σ w v≤z/Q by edge cancellation as in INACTIVE_TRANSFER.
Convexity and E(0)=0 give L_v≤Dv/U. Summing the frozen equations
L_v n_v=K L_v−d+Σg_vi n_child with weights w over nonroots gives
C=KΣw L_v−dH by cancellation. This proves (1).
Instead divide each equation by L_v before summing. Each child
of a nonroot then has coefficient w_child L_child/L_parent
on the right, at most w_child because values decrease. The
first-level sum Σ w n_v is at least C/D by high equality.
Consequently C/D≤KH−dΣ w/L_v. Cauchy gives
Σ w/L_v≥H²/(Σ w L_v)≥Q U H²/(Dz), proving (2).

The exact sum in (1) also gives C/D≤KH−KdH²/(C+dH)
by the same Cauchy argument, hence H≥C/(KD−d) with KD>d.
For the radial identity (2) in INACTIVE_TRANSFER the first-level
scores alone contribute at least C/D. Thus

    (K+1−C/Q)H ≥ C/Q+C/D.

These estimates remain valid for an arbitrary choice of maximizers.
