# Moving any suffix below a strict high-profit record

Use TERMINAL_GLOBAL's attaining seller, high normalization and full
activation. Suppose Y_{j−1}>x=max_{i≥j} Yᵢ for some j≥2. Even when
both sides have holes, the normalized tail gain must satisfy

    B=Σ_{i≥j} zᵢ > 1/10,    zᵢ=fᵢ(1−cᵢ)/q.

Put t=Σ_{0<i<j}zᵢ, Z=t+B, Q=P_{j−1}, U=1−Qx>c_{j−1},
D=E(U)/q=1−x+t, d=M/q, and n₀=n(U). Write n̄ for the
z-weighted average score at the high cutoffs of the tail.
Then n̄≥n₀ and the prefix scores are ≤n₀. Freeze a maximizing
certificate as in TERMINAL_GLOBAL and let H be its total nonroot
weight. We first prove

    D(H+n̄)+(x−t)n₀ ≤ Kx.                                   (1)

Increase all tail Yᵢ by the same relative amount ε
while fixing masses. Thus d has derivative −B. Move each nonroot
node v≥U by replacing 1−v by (1+ε)(1−v), keeping all others
fixed. Call the moving nodes tracked, and let W be their mass.
The high root stays fixed. The resulting certificate is feasible
for small positive ε:

* Parent values strictly decrease along edges. Nodes below U stay
  below the first tail cost. Tracked nodes stay above c_{j−1}.
  Their order relative to every tail cost is unchanged, including
  all zero gaps.
* At a tracked parent or the high root, the preceding contact
  c_{j−1} beats every tail cost bid strictly. This holds at 1 by
  the record gap and at lower values since its acceptance is
  smaller. More precisely bidding U, with acceptance F_{j−1},
  weakly beats all tail bids at 1 and hence at every tracked
  parent. Here c_{j−1}<U<cⱼ. Thus for each positive tail edge
  its cutoff lies at least at U. To the right of U the entire
  bidding problem is conjugated by the increasing affine map
  p ↦ 1−(1+ε)(1−p): every feasible price keeps its acceptance,
  profits scale by 1+ε and the tie rule is unchanged. Therefore
  the tail cutoff transforms by this same map, including if
  it equals U. A child fixed strictly below U remains allowed.
  At 1 the first tail cutoff is exactly U since some tail bid
  attains qx. This argument needs no internal ordering of the tail.
* For earlier ranks tail bids cannot matter whenever it is
  possible to miss that earlier rank: the preceding contact
  is then feasible and dominates the tail. A decrease in parent
  value only expands the earlier missed sets by monotonicity of
  acceptance. Earlier children lie below U and stay fixed.

Normalize each edge gain by q, writing gᵢ=fᵢ(v−cᵢ)₊/q.
At a tracked node E(v)/q=1+t−(1−v)/Q+Σ_tail gᵢ. Multiplying
by node weights and summing cancels incoming and outgoing tracked
flows, with untracked children only reducing the difference.
Root tail gains sum to B. Hence

    D W ≤ Σ_tracked w[1+t−(1−v)/Q] ≤ B.                      (2)

In the derivative of S/q the root contributes B n̄ directly
and the change of d contributes B H. Other local sources vanish
off the tracked set. At a tracked node normalized tail edge gains
have derivative gᵢ, while prefix gains have derivative gᵢ−zᵢ.
The normalized denominator has derivative E(v)/q−1−t.
Writing nᵢ for its child scores (zero if discarded), the remaining
local source after multiplication by that denominator is

    (K−n(v))(E(v)/q−1−t)+Σ gᵢ nᵢ−Σ_prefix zᵢ nᵢ
    = d−(K−n(v))(1+t)−Σ_prefix zᵢ nᵢ
    ≥ d−K(1+t)+n₀ ≥ −Kx+(x−t)n₀.

Here nᵢ≤n(v), and n₀≥K−d/D by testing U in the envelope.
The first inequality in the display uses n(v)≥n₀. Unfolding
multiplies each local source by its node weight. A positive
derivative is impossible, hence the last bound must be negative.
Using (2) gives (1). No envelope derivative is assumed.

Let e=n̄−n₀. High equality gives 1/q≤Z n̄−t e. Thus for
B≤1/10, since Z≥1/(K+1)>1/10,

    0≤e≤[(K+1)Z−exp Z]/t,
    Kx ≥ D H + exp(Z)/Z − [x−t(1+1/Z)]₊ e.

Use H≥log(1+Z/(1−x)) from TERMINAL_GLOBAL, t≥Z−1/10,
and exp Z−1−Z<K(1−x) by first branch activation. The resulting
two-variable inequalities are incompatible. Run python3 -B
verify_tail.py: PASS 2645. Each closed box uses degree-ten Taylor
and degree-63 positive atanh lower bounds at the lower Z and
lower x, and enlarges both nonnegative factors of the last
subtraction separately. No stationarity on the diagonal is used.
