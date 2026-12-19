# Cancellation of the moving leaf term

Assume FIRST_SWITCH with l≥2. Keep its notation J,w,Y,m,
A,α,c,r,T,K,h and t,G. Put H_J=Σ_J w and m₀=Y/H_J≤m.
For a parent with y=v−c define

    L(y)=K−Kh(t+G)/t².

This quantity is nonincreasing, including at ties. Indeed t
is the minimum of the decreasing affine first cutoffs. The
smallest winning positive index at reserve c is nondecreasing
as the bid slopes F_i increase. Hence G increases as well,
since every added rank has positive gain. Thus both 1/t and
G/t² increase. The claim holds even if L becomes negative.

INACTIVE_BYPASS (2) says Σ_J wy L=cT. By reversed covariance
under the original weights w, Σ_J wL≥cT/m₀. Subtracting the
common term Kh Σ_J wG/t² in BYPASS_PRICE gives

    T(1+c/m₀) ≤ T+Σ_J wL
               ≤ (1+r)Kh Σ_A wy/t²
               ≤ (1+r)α (KY−cT)/c.                          (1)

Parents at c in J' contribute only a nonnegative score that
can be dropped. The final step uses FIRST_SWITCH's reversed
covariance under wy/Y and t+G≥c. This removes the additive
o(1−α) in FIRST_SWITCH (1). In particular α>0 and the bound
uses the ordinary mean m₀, which may be smaller than m.

With s=V₁−c in the bypass case, m₀≤s/α because
αY=Σ_A wy≤s H_J. Writing R=cT/(KY), (1) gives

    1+r ≥ R/(1−R) (1/α+c/s).

## Two sharper price conditions

Set P=Q(1+r), as in CONTACT_PRICE. Equation (1) implies

    K P Y ≥ c C(1+H)[1+r+(1+c/m₀)/α]
          ≥ c C(1+H)(2+c/m₀).

Use P Y+Qc Hs≤z with Hs≥W and Hs≥H_J. Since P≤1,

    K(z−QcW) ≥ c C(1+H)(2+c/m₀),
    Kz ≥ c C(1+H)(2+c/m₀)(1+Qc/m₀).

Both also hold with m in place of m₀. For a numerical test
use m≤min(K/(K+1+H)−c,(b−c+Q loss)/(1−Q)).
The first bound follows from RATE §1 since each parent is a
low buyer and its value is at most the largest seller cost.
The second is CONTACT_MEAN.

## Reproduction

Run python3 -B verify_first_switch.py. The new rational checks
verify the monotonicity and the signed covariance before
substitution of stationarity, on 1160 configurations including
423 mixed-winner configurations and 524 ties. As before they
are algebraic regression checks, not attaining examples.

## Eight costs with five live ranks

Use CONTACT_PRICE with the two improved price conditions.
Put S=Kz/[C(1+H)]−2c>0. Then

    m ≥ c² [1+2Q+√((1+2Q)²+4QS/c)]/(2S).

This is the positive quadratic root after multiplying the
second price condition by m². Use upper S and lower c,Q.
For the first price condition use c² times scale divided by
1−2c times scale (meaning c² scale/(1−2c scale)), with
scale defined in CONTACT_PRICE. For the price caps themselves
insert lower c divided by upper m into the brackets. The
maximum parent bound increases with K and decreases with H.

Run clang++ -O3 -std=c++17 -ffp-contract=off verify_five_covariance.cpp
-o /tmp/fcov && /tmp/fcov. PASS 773677. The same count was
obtained replacing lo and hi by nextafter toward negative
and positive infinity. Thus Q<32647/32768 in the five-live,
two-inactive case of CONTACT_PRICE. Extending to 16323/16384
reached the guard near Q=.9962768555 and proves nothing there.
