# First switch via radial differentiation

Use x=1−s, r=s/x, u=a₁, R=r+u, δ=M/(qx), H total nonroot
weight, and S=S_raw. On a diagonal let T=S/(qx). For nodes v≥c₁
including the root put ℓ=(v−c₁)/(x(1−u)), z=R−uℓ, W=Σ_{v≥c₁} w.
The first adjoint satisfies

    J₁ = ∂ᵣT + H/q + K W − δ Σ_{v≥c₁} w(R+ℓ)/z².

Indeed the radial child gains divided by qx are independent of r.
Each nonroot denominator E/(qx) has derivative one, and δ'=1/q−1.
Unfolding the derivative through the tree gives
∂ᵣT=Σ_nonroot w(K−n(v)−δ'). In the formula for J₁ each node
at or above c₁ has rank-one cutoff xz and contributes
w[K−δ/z−δℓ/z²] from the child value and slope. The remaining
terms are H and Σ_nonroot,v≥c₁ w(K−n(v)). Restoring the omitted
rank-one leaves in this latter sum costs Σ w uℓδ/z² since their
weights are w uℓ/z and their score deficit is δ/z. This yields
the identity, including the ℓ=0 case.

At a minimizing diagonal S=1, ∂ᵣS=0 gives ∂ᵣT=1/q.
The first transverse derivative equals −qxu J₁ by scale stationarity.
A sufficient condition for strict positivity is therefore

    δ[(R+1)/r² + (W−1)/R] > (1+H)/q + K W.

This drops only nonnegative terms in the moment. Its universal
validity is open. verify_first.py checks the exact identity before
stationarity, using independent forward radial differentiation.
