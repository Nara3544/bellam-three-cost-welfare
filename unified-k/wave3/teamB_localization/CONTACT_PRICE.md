# Charging the first-price variation by the mean contact distance

Assume INACTIVE_BYPASS and BYPASS_PRICE, with Q≥1/2.
Use y=v−c, Y=Σ_J wy and m=Σ_J wy²/Y as in CONTACT_MEAN.
Let T=C(1+H)/Q, P=F₁/F=Q/Q₁ and Hs be the nonroot weight
at values at least c. Then

    K(z−QcW) ≥ c C(1+H)(2+Qc/m),
    Kz ≥ c C(1+H)(2+Qc/m)(1+Qc/m).

Indeed the first cutoff is the positive part of v minus the
maximum positive-cost profit divided by q. Each affine candidate
in this minimum has negative slope 1−F_i/q. On J the cutoff
lies in (h,c), so the first leaf score n₁ is nonincreasing in y.
By reversed covariance on J and then Cauchy,

    Σ_J w n₁ ≥ (Σ_J w / Y) Σ_J wy n₁ ≥ Σ_J wy n₁ / m.

By INACTIVE_BYPASS (2), n₁ ≥ K−δ/Z−δg/Z² and
Σ_J wy n₁ ≥ cT, since (1−c)R/Q₁=c. In BYPASS_PRICE,
f=2−Q₁ because Q≥1/2. Keeping only J in the nonnegative
leaf score sum and using the same upper bound on the motion gives

    T(1+c/m) ≤ (f/R)(KY/(1−c)−RT/Q₁).

Multiplying out, using P=Q/Q₁, yields

    K P Y ≥ c C(1+H)[1/Q₁+(1+c/m)/(2−Q₁)]
          ≥ c C(1+H)(2+Qc/m).

Here 1/Q₁+1/(2−Q₁)≥2 and 1/(2−Q₁)≥Q₁≥Q.
The cancellation in BYPASS_PRICE gives P Y+Qc Hs≤z.
Use Hs≥W for the first result and Hs≥Σ_J w≥Y/m for
the second. In particular the price test needs P Y, whereas
the charged ceiling controls QY only.

## Interval use

Let a=C(1+H)/(K(z−QcW)). The first result gives 1−2ac>0
and m≥Qac²/(1−2ac). Use lower a,c for this test.
CONTACT_MEAN gives m≤min(1−c,(b−c+Q loss)/(1−Q))
with loss an upper bound on c minus the weighted mean cutoff.
For upper mean M, c≤1/[a(2+Qc/M)] using lower c on the right.
This price cap can also reduce loss. The lower bound on m
is taken after the variance adjustment, since it is a bound
on the second-to-first moment ratio, not on Y/H.

For the second result let S=Kz/[C(1+H)]−2c>0. Then

    m ≥ Qc²(3+√(9+4S/c))/(2S).

Indeed r=Qc/m satisfies r²+3r≤S/c. Use an upper S before
evaluating the expression, justified by monotonicity of the
positive quadratic root. The moment checker also divides
the upper Kz/[C(1+H)] by (2+t)(1+t), t=Q_lower c_lower/M,
for a second price cap. Both bounds apply to any inactive
length, with the other tests in the C++ application specific
to five live and two inactive ranks.

## Upper band for eight costs

The following two runs both return PASS 163265.

    sed 's/{.8125,.828125}/{.996337890625,1}/' verify_five_moment_price.cpp >/tmp/mp4081.cpp
    clang++ -std=c++17 -O3 -ffp-contract=off /tmp/mp4081.cpp -o /tmp/mp4081 && /tmp/mp4081
    sed -e 's@^double lo(double x).*@double lo(double x){return nextafter(x,-INFINITY);}@' -e 's@^double hi(double x).*@double hi(double x){return nextafter(x,INFINITY);}@' /tmp/mp4081.cpp >/tmp/mp4081next.cpp
    clang++ -std=c++17 -O3 -ffp-contract=off /tmp/mp4081next.cpp -o /tmp/mp4081next && /tmp/mp4081next

Thus under the inherited inactive eight-cost hypotheses one needs
105/128<Q<4081/4096 by NESTED_POOLS and this upper band.
The upper band includes Q=1 only as a box endpoint. The code
skips division by 1−Q whenever Q.h=1. An attempted extension
to 255/256 stopped unresolved near Q=.9960985. A second rounding
implementation does not independently review the analytical steps.
