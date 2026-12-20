# Full activation from 401 costs

Assume the same unrestricted and attaining-pair hypotheses as
SHIFT_PRICE. Only 401≤k≤600 remains for this implication.
Here k' denotes BRIDGE's profit parameter. In addition to
SHIFT_PRICE impose the following necessary test on each box
whose upper startup length D satisfies D≤1.

## Matching the coordinates

Use LIVE_BLOCK notation b=c_l, c=c₁, y=Qh, C=1/F_l,
H=nonroot weight, z=live gain. At activation the posting bid
has profit q=(1−h)/h in level units. The first high record
has profit p=(1−b)/y and level (b−μ)/y=1+L. Consequently

    h=(1+r)/(1+r+p), C=(S+K)y, z=Jy, J=pk'−L,
    1−(p+1+L)y=μ, b≤(1+L)h.

Indeed at reserve c₁ the least maximizing rank is l by
LIVE_BLOCK. Its price b remains available up to b. Below c₁
the only additional competitor is posting to the zero group,
whose profit is strictly decreasing with reserve. At h that
profit is at most the rank-l profit by inactivity. A tie at
h does not change the value of the maximum. On (h,b) any
posting bid strictly below b either loses or would contradict
minimality of l at c₁ (on a flat CDF portion the left endpoint
strictly improves it). At b posting wins even against later
ties. Thus the right contact is exactly b, including when the
left endpoint is itself a contact. Scaling by the level unit
f₀h gives both p and 1+L as stated.

Here use STEP_LENGTH's z−μ=Sy−1 and μ≤(1−Q)b.
Also μ≥(1−Q)h implies (p+L)y≤1−h, so
1/Q≥(p+L)h/(1−h)≥(p+L)/p since h≥1/(1+p). Hence
α=(1−Q)/Q≥L/p. Thus y≥[1−(1+D)h]₊/p and
y≤1/(p+1+L).

## A tangent bound from the last inactive bid

Let x=c/h−1 and t=v/h−1 at a nonroot parent. Take x₀=0
except on the bands starting at 24 and 29 where x₀=.135
is the verified lower bound on x. Put T=(t−x₀)₊.
In INACTIVE_BYPASS (2), multiply by (1−c)/(Kc).
The left side is (C/Q)(1+H)/K. Each retained term on
the right, omitting weight, is at most

    (t−x)/(1+x) · u/(1+u) ≤ T u/(1+u)²,

where h(1+u) is the first leaf cutoff and 0<u≤x≤L.
Indeed the dropped g term is nonpositive. Testing the bid b
against posting below c bounds this cutoff by b−α(v−b)
when v>b. In fact at each reserve R missing rank one,
f₀(v−R)≥F_l(v−b). Divide by f₀ and take the supremum
over R. For v≤b the bound holds since the cutoff is ≤c.
Thus for P the box upper p,

    u ≤ D − (D/P)(T−D)   if T≥D.

For T≥D first use L−(L/P)(T−D), then L≤D since
positivity forces the factor of L to be positive.
For T<D use u≤D. The function u/(1+u)² is increasing
and concave on [0,1], so its tangent gives the bound

    D/(1+D)² · T [1−a(T−D)],  a=(1−D)/((1+D)P).

One may always take a=0, or reduce it since T<D already
allows the constant bound. For P≥9 round a down. By
T²≥4T−4 we may replace the last T times bracket by
[1−a(4−D)]T+4a. This is nonnegative even at omitted nodes.

Flow cancellation gives Σwt≤J−H. All first-level nodes
have v≥c by THREE_LIVE, hence ΣwT≤J−H−x₀W₀ with W₀
their total weight. For H≥M and W₀≥W put E=J_hi−M−x₀W.
It must be positive by the strict left side. The resulting
necessary inequality is

    (C/Q)(1+M)(1+D)² ≤ K D [E−a max(0,(4−D)E−4M)].

Indeed 1−a(4−D)≥4a for P≥9, so replacing H by M is safe.
The maximum uses also the independent a=0 test.

## Computation of M and W

Use B=5.048 and the lower bound R=(S_lo+4)h_lo for C/Q.
Apply INACTIVE_MASS (2) with the HARMONIC score bound,
retaining R in both places instead of decreasing it to C.
For τ an upper log C from C≤(S+4.048)/(p+1+L), set

    A=τ−y_lo [J_lo−(S_hi+4.048)/B]₊/(1−h_lo),
    j=−log(1−(1+4/S_hi)/B),
    M=(R+B A j/(A−j))/(B−R).

This debit is at most (z−C/B)/(1−b) by z=Jy, b≥h.
The logarithm uses C/(1+z−μ)=(S+K)/S. For first-level
weight apply HARMONIC to all z_i, using 1−μ≤1,
j₀=log(1+y_lo[J_lo]₊), W=τj₀/(τ−j₀).
Both logarithmic lower bounds use two positive terms of
the atanh series. The upper log uses STARTUP's logone.
Nonpositive denominators exclude a box by HARMONIC or radial
stationarity. The code uses the full upper p in the tangent.

## Replay

CHORD_WITNESS at m=400 gives excess ≥4205049/10^12 for
δ=.009. Repeat SHIFT_PRICE with cap 4.047 (18·4.047³<1200)
and projected errors .035,.040,.024,.014,.005 for the
first five optional rows. Later rows are unchanged.
Use 600 instead of 900 in both finite decrements. For
24≤S≤30 use log 12<2.49 and omitted loss ≤.0275 in
SHIFT_PRICE, retaining 1.10. The base error becomes
max(.0231,.0262−.5r). For 20≤S≤24 the FINITE_GAP
budget similarly gives pk'<10 (otherwise p≤13, k'≥10/13).
Use p≥9, log 11<2.4 and omitted loss ≤.025 for coefficient
1.11 and error .0235. Below 20 use (20/16+3)·.009≤.039.
At r≥.0074 use .0231 throughout S≤30 since Δ≥δ.

    python3 -B verify_cap4047.py
    python3 -B verify_coupled_price.py
    python3 -B verify_coupled_price.py --python

The global margins in trillionths are 15596358639 and
250381488. Startup box counts in increasing band order are
6647 12145 194159 28555 6523 7323 14913 18813 23735.
