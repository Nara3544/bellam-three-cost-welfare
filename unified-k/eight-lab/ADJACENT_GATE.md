# ADJACENT_GATE — Adjacent-hazard stationarity differences at the eight-cost milestone

**Status.** The general hazard residual, the adjacent-difference identity, and the
prefix-cancellation structure of the diagonal tree are derived and verified in exact
`Fraction` arithmetic. Three global restrictions on adjacent hazards at a hypothetical
minimizing diagonal below `tau* = 204903/250000 = 0.819612` are stated as conjectures
with exact-arithmetic counterexample searches: an **ordering** restriction (hazards
strictly increasing), a **ratio floor** `a_m > a_{m+1}/4`, and **monotonicity** of the
gate residual. The ordering and ratio-floor conjectures survived 35,863 and 7,961
adversarial exact-rechecked configurations respectively; the sufficient sign condition fails
at `rho = 1/3` and `rho = 1/2` (67 exact counterexamples to the sign test). These points need not satisfy stationarity. None of the conjectures is proved; the exactly proved content is the
identity/structure layer in sections 1–3.

**Scope.** Equal-profit diagonal family only, seven positive hazards, at a hypothetical
**interior** minimizer with `F < tau*` (so all eight stationarity equations hold).
Candidate domain `D'` = the section-10 domain of [DIAG_STATIONARY.md](DIAG_STATIONARY.md)
(`A in [177/512, 403/512]`, `19/1000 < r <= 15/64`, `a_i < 3/10`) intersected with the
earlier floor `a_i > 3/125000`. The stronger `a_i > 3/50000` follows from [DIAG_NEAR_FACE.md](DIAG_NEAR_FACE.md) section 9. The search retains the larger domain for reproducibility. Nothing here addresses off-diagonal
sellers, unrestricted `gamma_8`, adverse ties, or degenerate faces. No git or delegation
was used.

**Conventions.** Hazards are `al[0..6]` (0-based); the docs' 1-based `a_i` is `al[i-1]`,
so `a_7 = al[6]` is the hazard offered only at the root. Root rank 7,
`r = (1-x)/x`, `q = prod(1-a_i)`, `A = sum a_i`, `M = 1 - q(1+xA)`, `p_j = sum_{u<j} a_u`.

---

## 1. Normalized tree and the general hazard residual

The diagonal tree (`components` in [diag_stationary_pilot.py](diag_stationary_pilot.py))
has one nonroot node per nonempty subset `S` of `{0..6}`, reached by the decreasing path
of `S`. With `D_v = r + p_rank(v) + z_v` and normalized weight `Wcal_v = w_v * D_v`,

```
G = sum_v Wcal_v,        H = sum_v Wcal_v / D_v,
B = 1 + M*H,             L = q*x*G,             K = B/L (own odds).
```

`G` and `H` are **q-free and M-free**: they depend on the hazards only through the tree
(`r`, prefix sums, gap products, branch hazards). `q` and `M` enter only through
`B = 1+MH` and `L = qxG`.

Let `S_raw = 1 - B + K*L` with `K` frozen at own odds, and define the general hazard
residual `E_m := dS_raw/da_m = -B_m + K*L_m`. Exact identity (verified in replay,
all `m`, including the `m = 6` case of DIAG_STATIONARY section 4):

```
E_m = q*x*H - M*H_m + B*G_m/G - (1+H)/(1-a_m),
∂F/∂a_m = -L * E_m / (B+L)^2.
```

Since `L > 0`, interior stationarity in hazard `m` is exactly `E_m = 0`; a hypothetical
interior minimizer below `tau*` satisfies `E_m = 0` for all `m = 0..6` and `E_r = 0`.

## 2. Adjacent difference and the gate residual

Let `delta_m := ∂_m - ∂_{m+1}`, i.e. the perturbation `a_m += eps, a_{m+1} -= eps`.
Subtracting the residuals of section 1, the `q*x*H` terms cancel and

```
Delta_m := E_m - E_{m+1}
         = -M*delta H + (B/G)*delta G
           - (1+H)*(a_m - a_{m+1}) / ((1-a_m)(1-a_{m+1}))        (exact, verified).
```

Multiplying by the positive weight `w_m = (1-a_m)(1-a_{m+1})/(1+H)` gives the **gate
residual**

```
Theta_m := w_m * Delta_m = Psi_m - (a_m - a_{m+1}),
Psi_m   := w_m * (-M*delta H + (B/G)*delta G).
```

At the hypothetical minimizer `Delta_m = 0`, hence `Theta_m = 0`, i.e.

```
a_m - a_{m+1} = Psi_m      for every m = 0..5.                     (GATE)
```

`Psi_m` is the tree-carried part; the restrictions below bound it globally.

## 3. Prefix cancellation (exact structure, verified in replay)

Under `delta_m`:

1. **Prefix sums:** `delta p_j = 1_{j = m+1}` — among all prefix sums only `p_{m+1}`
   moves (by `+eps`). Verified exactly for all pairs.
2. **Zero classes:** every node with `S ⊆ {0..m-1}` (entirely below the pair) or
   `S ⊆ {m+2..6}` (entirely above) has `delta Wcal_v = delta D_v = delta w_v = 0`
   **exactly**. So `delta G`, `delta H` are carried only by (i) *local* nodes whose
   path passes through `m` or `m+1`, and (ii) *jump* nodes whose path skips both but
   crosses from above to below; jump contributions enter only through gap products
   containing **both** pair members, i.e. through the symmetric combination
   `(a_{m+1}-a_m)/((1-a_m)(1-a_{m+1}))`. Verified exactly at rational points for all
   six pairs (127 nodes classified per pair).
3. **Dead edges:** a root child has `z = 0`, so the edge root-child `j -> branch j-1`
   has `s = 1` and identically zero gain; every node whose path starts
   `root -> j -> j-1` has `w_v = 0` (63 of the 127 nonroot nodes). Verified exactly.

## 4. Conjectured global restrictions and counterexample search

All searches run over `D'` with adversarial exact rational samples (domain corners in
`A` and `r`, pairs at the `3/125000` floor, extreme ratios, all six pairs); every float
hit is re-verified in exact `Fraction` arithmetic. Saved output:
[adjacent_gate_search.log](adjacent_gate_search.log) (`--nsamp 1500`).

| # | Conjecture (over `D'`) | Consequence at the minimizer | Search result |
|---|---|---|---|
| C1 | `Theta_m < 0` whenever `a_m >= a_{m+1}` | `a_0 < a_1 < ... < a_6` (strictly increasing hazards) | **held**: 35,863 configs, max `Theta = -1.27e-9`, no counterexample; worst case is a diagonal pair at the floor, where the sampled margin is small |
| C1a' | on `a_m = a_{m+1}`: `delta G < 0 < delta H` | implies C1 on the diagonal (`M, B, G, w_m > 0`) | **held**: max `delta G = -8.6e-10`, min `delta H = +3.2e-9` |
| C2 | `Theta_m > 0` whenever `a_m <= rho*a_{m+1}` | adjacent ratios `a_m/a_{m+1} in (rho, 1)` | **held at rho = 1/4** (7,961 configs, min `Theta = +9.5e-5`); **refuted at rho = 1/3 and 1/2** (67 exact counterexamples, e.g. `m=0, rho=1/2, Theta = -0.377`) |
| MONO | `Theta_m` non-increasing in `a_m` at fixed others | unique gate root per configuration | **held**: 54,065/54,065 scan steps |

**Combined conjecture.** At any hypothetical interior minimizing diagonal below
`tau*`,

```
a_{m+1}/4 < a_m < a_{m+1}     for all m = 0..5,
```

i.e. the hazards are strictly increasing in rank with adjacent ratios in `(1/4, 1)`
(in 1-based doc notation `a_1 < a_2 < ... < a_7` with `a_i/a_{i+1} in (1/4, 1)`).
The optimal ratio bound remains open. Among the tested values, `rho = 1/4` is the largest tested value
with no counterexample.

**Caveats.** Small observed margins near the positive floor may require
fine subdivision. They do not rule out a uniform bound. In particular,
an analytic proof of C1a' (`delta G < 0 < delta H` on the
diagonal) would give the ordering on the diagonal. C2 at `rho = 1/4` has minimum
margin `+9.5e-5` over the tested sample and is not proved. MONO is a scan pilot.

## 5. Near-stationary pilot (counterexample search for the milestone itself)

Float gradient descent on `F` over `D'` from 12–24 random starts
(`adjacent_gate.py stationary`): the best point found has

```
F = 0.81961253,   F - tau* = +5.3e-7 > 0,
al ≈ [0.0476, 0.0599, 0.0692, 0.0761, 0.0813, 0.0858, 0.0898],  x ≈ 0.91666,
```

the same basin as the rational witness in [diag_stationary_pilot.py](diag_stationary_pilot.py)
`identities`. **No counterexample to the milestone was found** (`F > tau*` at the best
point). The near-minimizer's hazards are **strictly increasing** with adjacent ratios
in `[0.795, 0.961] ⊂ (1/4, 1)` — consistent with C1 + C2 — and the exact gate
residuals there are `O(1e-3)` (the point is near-stationary, `|grad F| ~ 4e-4`, not
exactly stationary). This is a pilot, not a coverage proof.

## 6. What is proved vs conjectured

* **Proved exactly** (replay `identities`, `Fraction` arithmetic, cross-checked
  against `diag_stationary_pilot.components`): the `E_m` closed form and
  `∂F/∂a_m = -L E_m/(B+L)^2`; the `Delta_m` identity and `Theta_m = w_m Delta_m`;
  `delta p_j = 1_{j=m+1}`; the zero classes of section 3.2; the dead edges of
  section 3.3.
* **Conjectured, with exact-rechecked counterexample searches only**: C1, C1a',
  C2 at `rho = 1/4`, MONO, and the combined restriction of section 4. C2 at
  `rho >= 1/3` is **refuted** by exact counterexamples.

## 7. Replay

From this directory, single core, standard library only:

```sh
python3 -B -u adjacent_gate.py identities                 # exact proofs (~5 s)
python3 -B -u adjacent_gate.py search --nsamp 400        # counterexample search (~1 min)
python3 -B -u adjacent_gate.py search --nsamp 1500       # saved log run (~7 min)
python3 -B -u adjacent_gate.py stationary --nstart 12    # near-stationary pilot (~1 min)
python3 -B -u adjacent_gate.py all --nsamp 400 --nstart 12
```

`identities` and the exact recheck inside `search` use `Fraction` throughout; floats
appear only in the `search` scan and the `stationary` pilot, and every float hit is
re-verified exactly. Run with `-B` and assertions enabled.

## 8. Files

| File | Role |
|---|---|
| [ADJACENT_GATE.md](ADJACENT_GATE.md) | This note |
| [adjacent_gate.py](adjacent_gate.py) | Exact identities/structure, counterexample search, near-stationary pilot |
| [adjacent_gate_search.log](adjacent_gate_search.log) | Saved `--nsamp 1500` search output |
