# EQUAL_ADJACENT — Equal adjacent hazards at arbitrary rank

**Status.** The adjacent-label transposition gives exact conditional identities at
arbitrary finite rank, but it does **not** give universal signs. Both the unrestricted
equal-hazard form of C1 and the stronger C1a′ sign claim are refuted below by exact
rational counterexamples. The counterexamples are outside the narrower seven-hazard
domain `D'` of [ADJACENT_GATE.md](ADJACENT_GATE.md); consequently the original C1 and
C1a′ conjectures **on `D'` remain open**, not refuted. A deterministic 54-point `D'`
control replay still has `delta G < 0 < delta H` and `Theta < 0`, but that is only a
finite control, not a coverage proof. No git or delegation was used.

**Conventions.** Labels are 0-based, `al[0..n-1]`, and the adjacent pair is
`m,m+1`, where `0 <= m < n-1`. On the diagonal write

```
a_m = a_{m+1} = a,       delta = ∂_m - ∂_{m+1},
```

so the perturbation is `a_m += eps, a_{m+1} -= eps`. Here `r > 0`,
`x = 1/(1+r)`, `p_i = sum_{u<i} a_u`, `q = prod(1-a_i)`, `A = sum a_i`, and
`M = 1-q(1+xA)`. All hazards are in `(0,1)` unless a degenerate limit is explicitly
mentioned.

## 1. Tree contributions and the gate

Condition on an incoming state `(j,z,w)`. For a child `i < j`, define

```
s_i = (1-z) prod_{u=i+1}^{j-1}(1-a_u),
u_i = a_i(1-s_i),
D_i = r+p_i+a_i s_i,
V_i = w u_i,                 W_i = V_i/D_i.
```

The child state is `(i,a_i s_i,W_i)`, and the root state is `(n,1,1)`. A node
contributes `V_i` to `G` and `W_i` to `H`:

```
G = sum_v V_v = sum_v W_v D_v,       H = sum_v W_v.
```

Also `B = 1+M*H`, `L = q*x*G`, `K = B/L`, and `F = K/(1+K)`. At equal adjacent
hazards the gate residual of ADJACENT_GATE section 2 is

```
Theta_m = omega_m (-M delta H + (B/G) delta G),
omega_m = (1-a)^2/(1+H) > 0.
```

On the open parameter cube `M > 0`: indeed `q <= 1/(1+A)`, hence
`q(1+xA) <= (1+xA)/(1+A) < 1`. Thus `B,G,H,C` below are positive.

## 2. Exact weighted-mean and own-odds forms

Put

```
C = H + 1/M,       R = G/C = M*G/B.
```

`R` is the tree-weighted mean denominator: assign every nonroot node its weight
`W_v` and denominator `D_v`, and assign the root an additional mass `1/M` at
`D=0`. The total mass is `C` and the weighted denominator sum is `G`.

At equal adjacent hazards,

```
delta q = delta A = delta M = delta(qx) = 0.
```

The first two follow from `delta a_m = 1`, `delta a_{m+1} = -1`, and equality of
the two hazards; the others then follow from their definitions. Therefore
`delta C = delta H`, and direct differentiation gives

```
delta R = (C delta G - G delta H)/C^2,
Theta_m = omega_m * M*C^2/G * delta R.                  (MEAN)
```

The multiplier in (MEAN) is positive. Hence, **on the equal-hazard diagonal**,

```
Theta_m < 0  iff  delta R < 0.
```

There is also the exact own-odds identity

```
K = M/(q*x*R),       delta K/K = -delta R/R.
```

Thus `Theta_m < 0` is equivalent to `delta K > 0`, equivalently `delta F > 0`.
This reformulation does not itself prove a sign, but it makes the required
path-pairing statement precise: adjacent transfer must lower the weighted mean
denominator `R`.

## 3. Conditional transposition at arbitrary rank

Fix an incoming state `(j,z,w)` with `j > m+1`, and hold `z,w` fixed while
differentiating the hazards. Define

```
P = prod_{u=m+2}^{j-1}(1-a_u),       T = r+p_m,       s = P(1-z).
```

Transpose the adjacent labels in the two child edges `m` and `m+1`. At
`a_m=a_{m+1}=a`, their exact contributions are as follows. Here `V` is the
`G` contribution and `W=V/D` is the `H` contribution.

| Quantity | Lower edge `m` | Upper edge `m+1` |
|---|---|---|
| gap | `s_L=(1-a)s` | `s_U=s` |
| denominator | `D_L=T+a(1-a)s` | `D_U=T+a(1+s)` |
| gain | `V_L=w a[1-(1-a)s]` | `V_U=w a(1-s)` |
| `delta V` | `+w(1-s)` | `-w(1-s)` |
| `delta D` | `s` | `1-s` |
| `delta W` | `w[(1-s)T-a^2s]/D_L^2` | `-w(1-s)(T+2a)/D_U^2` |

To derive the table, substitute `a_m=a+eps`, `a_{m+1}=a-eps`, use
`p_{m+1}=p_m+a_m`, and differentiate at `eps=0`. In particular,

```
D_U-D_L = a(1+a s) > 0,
V_L-V_U = w a^2 s >= 0,
W_L > W_U,
delta V_L + delta V_U = 0.                              (PAIR)
```

So the transposed lower edge has the smaller denominator and the larger weight,
and the two conditional `G` derivatives cancel. Neither fact signs the total
`H` derivative.

The incoming state is decisive:

* **Root state.** If `z=1`, then `s=0` and

  ```
  delta W_L + delta W_U = w a^2/[T(T+a)^2] > 0.
  ```

* **Nonroot state.** If `j=m+2` and `z=0`, then `P=1`, `s=1`, and

  ```
  delta V_L = delta V_U = 0,
  delta W_L + delta W_U = -w a^2/D_L^2 < 0.
  ```

Thus the same arbitrary-rank transposition has positive conditional `delta H`
at the root and negative conditional `delta H` at a nonroot incoming state. In a
full tree, `z,w` can themselves vary and the two subtrees have descendants, so
the conditional table cannot be summed as though all incoming states were root
states.

## 4. Path classes: what transposition does and does not pair

A root-to-node path is a strictly decreasing word. Let `tau` transpose the labels
`m,m+1`.

1. **Exactly one of the two labels.** `tau` gives a valid decreasing path and
   pairs the two paths. Section 3 conditions on their common incoming state at
   the divergence.
2. **Both labels.** The subset is fixed by `tau`. Equivalently, a literal word
   transposition changes the consecutive word `m+1,m` to `m,m+1`, which is not a
   valid decreasing path. Thus `tau` supplies no distinct partner in either
   interpretation; these self-fixed paths can have nonzero derivatives and must
   be analyzed separately.
3. **Neither label.** Paths entirely below or entirely above the pair have zero
   first-order derivatives. A jump path crossing from above to below has zero
   derivative **at equality**: its incoming state is stationary and its gap
   contains the symmetric product `(1-a_m)(1-a_{m+1})`, whose `delta` derivative
   vanishes when `a_m=a_{m+1}`.

Consequently, a proposed global proof that pairs only exactly-one paths and
assigns them a root-like sign misses both the incoming-state reversal in section
3 and the self-fixed both-label class. The exact counterexamples below exploit
precisely this obstruction.

## 5. Small-rank signs and exact counterexamples

### 5.1 Rank two: C1 holds, but strict C1a′ already fails

For `al=(a,a)`, the only nonroot contributions are the two root children, and

```
G = 2a,       H = a/r + a/(r+a),
delta G = 0,  delta H = a^2/[r(r+a)^2] > 0.
```

Therefore `Theta = -omega M delta H < 0` for every `a in (0,1)` and `r>0`.
This proves the equal-hazard C1 sign at rank two, while the strict C1a′
requirement `delta G < 0` is false because `delta G=0`.

### 5.2 Rank three, lowest pair: an exact sign criterion and C1 counterexample

First allow unequal hazards `al=(u,v,b)`. The live paths give

```
S = r+u+v,       D = r+u(1-v),
G = u+v+b + b*u*v/S,
H = u/r + v/(r+u) + b/S + b*u*v/(S*D).
```

Now set `u=v=a`, `S0=r+2a`, and `D0=r+a(1-a)`. Differentiating the unequal
formulas in the direction `delta` yields

```
delta G = 0,
delta H = a^2/[r(r+a)^2] - b*a^2/(S0*D0^2),
Theta = -omega*M*delta H.
```

Since all denominators are positive,

```
Theta < 0  iff  S0*D0^2 > b*r*(r+a)^2.                  (R3-SIGN)
```

Take the exact rational point

```
al = [9/10,9/10,9/10],       r = 1/10,       x = 10/11,       m = 0.
```

Then `S0=19/10`, `D0=19/100`, and

```
S0*D0^2 = 6859/100000 < 9/100 = b*r*(r+a)^2,
```

so (R3-SIGN) gives `Theta > 0`. Exact evaluation gives

```
M = 5481/5500,       G = 5859/1900,       H = 44739/3610,
delta G = 0,         delta H = -173421/68590,
B = 265069459/19855000,       omega = 361/483490,
Theta = 135788643/72178150000 > 0.
```

This is an exact counterexample to arbitrary-rank equal-hazard C1 and to C1a′.
The two conditional transpositions explain it: the root pair contributes
`+a^2/[r(r+a)^2]` to `delta H`, while the nonroot `s=1` pair contributes the
larger negative term `-b*a^2/(S0*D0^2)`; all `delta G` contributions cancel.

### 5.3 Rank four, interior pair: both strict signs reverse

Take

```
al = [1/10,9/10,9/10,4/5],       r = 1/5,       x = 5/6,       m = 1.
```

Exact rational evaluation gives

```
G = 113601/36400,                 delta G = 873/189280 > 0,
H = 1509536/253461,               delta H = -15888255/311663716 < 0,
M = 19883/20000,
B = 1096353884/158413125,
omega = 253461/176299700,
Theta = 2339831389400997/26720628494100800000 > 0.
```

Thus this single interior-pair witness refutes both parts of C1a′
(`delta G < 0 < delta H`) and the equal-hazard C1 sign (`Theta < 0`). It also
shows that the failure is not merely the rank-two/rank-three boundary phenomenon
`delta G=0`.

### 5.4 Seven nodes, still outside `D'`

The replay also checks the exact rational input

```
al = [9/10]*7,       r = 1/10,       m = 0.
```

It asserts in `Fraction` arithmetic that `delta G < 0`, `delta H < 0`, and
`Theta > 0`; the diagnostics are

```
delta G = -5.887765545460e-02,
delta H = -4.386619887511e+00,
Theta   = +1.617359185320e-03.
```

The exact fraction is omitted here only for readability. This witness has the
same node count as ADJACENT_GATE but violates its hazard cap and total-hazard
range, so it is not a counterexample on `D'`.

## 6. Consequence for ADJACENT_GATE C1

| Claim | Result here |
|---|---|
| Arbitrary-rank C1a′: `delta G < 0 < delta H` on equality | **Refuted** by the rank-four exact witness; rank two also has `delta G=0`, and rank three has `delta H<0` |
| Arbitrary-rank equal-hazard C1: `Theta < 0` on equality | **Refuted** by the exact rank-three, rank-four, and rank-seven witnesses |
| Original C1/C1a′ restricted to seven hazards and `D'` | **Open**. Every counterexample above is outside that scope |
| Original `D'` sign behavior | 54 deterministic exact controls passed, cross-checked against `adjacent_gate.py`; this is not a proof |

Accordingly, this note does not claim to refute the scoped ordering conjecture or
to prove the milestone. A proof on `D'` must use the actual distribution of
incoming states and must account for both-label paths; the local transposition
identities alone are insufficient.

## 7. Replay

From this directory, single core and standard library only:

```sh
python3 -B -u equal_adjacent_replay.py | tee equal_adjacent_replay.log
```

All proof checks use exact `Fraction` dual numbers. Floats appear only in the
short rank-seven diagnostics. The replay checks:

* 360 arbitrary-rank conditional transposition cases, including both incoming-state
  sign regimes;
* 56 complete exact trees at ranks 2 through 8, including path transposition and
  the below/above/jump zero-derivative classes;
* the weighted-mean, own-odds, and gate identities at every evaluated point;
* the rank-two and rank-three closed forms and every displayed exact fraction;
* the rank-seven out-of-`D'` sign assertions; and
* 54 deterministic original-`D'` controls, cross-checked against
  `adjacent_gate.residuals`.

Saved output:

```text
LOCAL PAIR PASS 360 arbitrary-rank/incoming-state cases; root pair delta-H > 0 and nonroot s=1 pair delta-H < 0
FULL TREE PASS 56 exact equal-pair trees, ranks 2..8; path classes {'below': 438, 'above': 438, 'jump': 606, 'both': 1538, 'single': 3076}; below/above/jump derivatives all zero
RANK 2 PASS delta-G=0, delta-H=a^2/(r(r+a)^2)>0, Theta<0
RANK 3 EXACT C1 COUNTEREXAMPLE al=[9/10,9/10,9/10], r=1/10, m=0
  delta-G=0; delta-H=-173421/68590; Theta=135788643/72178150000 > 0
RANK 4 INTERIOR-PAIR EXACT C1/C1a' COUNTEREXAMPLE al=[1/10,9/10,9/10,4/5], r=1/5, m=1
  delta-G=873/189280 > 0; delta-H=-15888255/311663716 < 0; Theta=2339831389400997/26720628494100800000 > 0
RANK 7 OUT-OF-D' EXACT SIGN PASS al=[9/10]*7, r=1/10, m=0 (exact fraction omitted only for readability)
  delta-G=-5.887765545460e-02; delta-H=-4.386619887511e+00; Theta=+1.617359185320e-03 > 0
ORIGINAL D' CONTROL PASS 54 deterministic exact points; delta-G<0<delta-H and Theta<0, cross-checked against adjacent_gate (finite pilot, not a coverage proof)
EQUAL ADJACENT REPLAY OK: arbitrary-rank counterexamples are exact; the original seven-hazard D' conjecture remains open
```

## 8. Files

| File | Role |
|---|---|
| [EQUAL_ADJACENT.md](EQUAL_ADJACENT.md) | This note |
| [equal_adjacent_replay.py](equal_adjacent_replay.py) | Exact arbitrary-rank identities, counterexamples, and controls |
| [equal_adjacent_replay.log](equal_adjacent_replay.log) | Saved passing replay output |
