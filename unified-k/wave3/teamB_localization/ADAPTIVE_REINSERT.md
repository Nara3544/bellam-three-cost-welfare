# Adaptive reinsertion at an inactive first high contact

In RECORD_REINSERT's setting the high profit gap obeys

    F₁(1−c)−q(1−h) > f₁(1−c)/3.

This strengthens REENTRY_MARGIN for weak first records, including
ties. Use Q=q/F₁, C=1/F₁, u=1−Q, b=h/c, v=1−b,
R=cQ/(1−c), t=log C and e=Σ_suffix nonroot wℓ as in RECORD_CAP.
Write τ=u/(Rv)>1 by REENTRY_MARGIN. The claim is τ>3/2.

## The suffix moment

First e<1/2. Otherwise t≥a≥e≥1/2. From RECORD_REINSERT,
Hs≥1+e≥3/2, so R=(a−e)/Hs≤1/25 since t<14/25.
On the other hand

    KR>δ≥exp(t)−1−t+R(t+u)/Q.

Indeed δ=C/(1−c)−1−R−a and C≥1+t. Hence
R>r₀=(1/8+1/48+1/384)/(91/20−1/2) by degree-four Taylor.
Now a≥a₀=1/2+3r₀/2. By RECORD_CAP,

    R Hs ≥ r₀ a₀/(1/25+1+a₀/2−a₀/(14/25)) > 3/50,

contradicting a−e<3/50.

Let J be the parents of active first leaves and e_J=Σ_J wℓ.
Write Z=R−uℓ at such parents.

## A comparison tuned to τ

Assume τ≤3/2. Put k=τ/(2τ−1) in (0,1), and change the first
hazard to p=Rvk, moving by d=u−p. The high root, previously
discarded, contributes at least

    K R v² k(1−k)/(1−vk)

after the move, since its normalized mean decreases. Let B(d)
be the braces in INACTIVE_REENTRY (1), with d the step size.
For each active parent Z>Rb, so ℓ<1/τ. Hence

    ℓ/(Z+dℓ)=ℓ/(R−pℓ) ≤ 1/[R(τ−vk)].

Set L=R(τ−vk). Apply exactly the stationary cancellation of
REENTRY_MARGIN with L instead of R₀+d. For A=RC/Q² this gives

    L B(d) ≤ L A(1+H)/(Q+d) + K e_J−A(1+H) + A Q H/(Q+d)
           = K e_J + A[(L−d)(1+H)−Q]/(Q+d).

Here L−d=Rτb. If e≤3/10, drop the negative term and
use A(1+H)≤K e_J. Then L B(d)/K is at most
(3/10)[1+(3/22)(3/2)/(37/50)]<1/2 since R<3/22 and Q>37/50.

If e>3/10, use Z>Rb to bound the first-leaf weight by
R b(H−Hs)≤u e. Since R Hs=a−e, we obtain
R b(1+H)≤R+t−Qe. Consequently

    (L−d)(1+H) < (3/2)[3/22+14/25−(37/50)(3/10)] < Q.

Thus L B(d)/K≤e_J≤e<1/2 in this case as well.

The necessary comparison K R v² k(1−k)/(1−vk)≤d² B(d)
now implies

    1/2 > L B(d)/K ≥ k(1−k)(τ−vk)/[(1−vk)(τ−k)²]
      ≥ k(1−k)τ/(τ−k)² = 1/[4(τ−1)] ≥ 1/2,

contradicting the suffix moment estimate. Finally the gap
equals qx(u−Rv) with x=(1−c)/Q, proving the claim.

Run python3 -B verify_adaptive_reinsert.py for the rational
endpoint inequalities and regression of the optimized quotient.
