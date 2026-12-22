# Startup decay valid: the later-level mass deduction at the [30,32] seam

> **Scope.** This note continues the `[30,32]` startup-gap work of
> [startup-jumps](../startup-jumps/README.md) using only the corrected
> deduction of its last section.  The full-mass exponential subtraction of
> startup-jumps §2 is invalid for buyers at `u ≤ 1+s` (§1 below); its 91%
> gap-reduction figure is **not used anywhere in this directory**.  All new
> files are confined to this directory.  No inherited source or certificate
> was edited, no git operation or delegation was used.

## Verdict

1. **The full-mass subtraction is unsound (exact).**  A low-buyer atom at
   level `u=1` has `K(1,u)=K(1+s,u)=0` under the zero extension, so it
   contributes no decay, yet the full-mass formula subtracts
   `(exp(s/p)-1)·mass` for it.  Deterministic counterexample plus 94/400
   random-instance violations, all in exact `Fraction` arithmetic
   (`verify_deduction.py` Test 1).

2. **The corrected deduction is implemented and exactly verified.**  With
   `Z(s)=∫K(1+s,u)dν(u)` (kernel extended by zero at `u≤1+s`), `B≥Z(0)`,
   and certified later-level mass `W≤ν({u≥1+x₀})`,
   ```
   Z(s) ≤ B − (exp(min(s,x₀)/p)−1)·(W−B)₊
   ```
   holds on all 582 random discrete instances tested exactly, including the
   pointwise drop bound on `{u≥1+min(s,x₀)}` and nonnegative drop off it
   (Test 2).  The directed fixed-point implementation rounds every step the
   conservative way (Test 4).

3. **Effect at the reported seam: real but small; nothing closes.**  At the
   unresolved leaf `(p,k,r,L)≈(20.969,0.431,0,0.388)` with its
   C++-extracted `box_mass=1.9359, box_x=0.3354, box_w=1.8093`:
   - full-sum gap (N=2048, no early stopping): **353,425 → 350,354**
     fixed units (−0.87%) from the C++ linear WINDOW factor to the valid
     exponential factor;
   - pointwise `r` threshold (diagnostic, box params held at leaf values):
     **r\* ≈ 0.00139494 → 0.00138102**;
   - the leaf **still fails** in every mode at N ∈ {2048, 4096, 8192};
   - 6 further boxes near the seam, extracted with their own real
     `box_mass/box_x/box_w` from the inherited checker, **all fail** in both
     modes (linear full-sum gaps 145,060–200,616; the exp-mode gain is only
     ~3.1k units per box, so nothing flips).
   The replica was validated against the C++ deep-integral result on all 6
   extracted boxes (6/6 match) and reproduces two independent inherited
   numbers exactly (the 353,425 full-sum gap and r\* ≈ 0.00139494 of
   startup-jumps §1.4/§2.4).

4. **Multi-threshold nested extension: derived, exactly verified, but no
   second certificate exists.**  For nested thresholds `x₀<…<xₘ` with
   certified masses `Wᵢ≤ν({u≥1+xᵢ})`, the no-double-count form is
   ```
   drop ≥ c₀(W₀−B)₊ + Σ_{i≥1} (cᵢ−cᵢ₋₁)(Wᵢ−B)₊,   cᵢ = exp(min(s,xᵢ)/p)−1
   ```
   (summation by parts over the nested sets).  It never exceeded the true
   drop in 578 exact instances, while the naive nested sum `Σ cᵢ(Wᵢ−B)₊`
   **did** overcount in 8/600 instances — the double count is demonstrated,
   not just asserted (Test 3).  However, the inherited machinery certifies
   exactly **one** threshold: `box_x=x₀` (TANGENT_PRICE iteration) with
   `box_w=W` (HARMONIC first-level mass floor, level `≥1+x₀` by THREE_LIVE).
   SECOND_LAYER's `N` is a second-level *score* bound, not a mass at a
   deeper level, and its own note warns that combining prefix corrections
   with `N` could double count second-level nodes.  So the multi-threshold
   form is implemented (`decay_valid.py --mode multi`) and verified, but
   consumes only the single actual certificate at the seam.

5. **Finite-horizon eligible-kernel ratio: derived, not instantiable from
   current certificates.**  Since all low levels satisfy `u≤t<S≤54`,
   `1−K(1,u)=Ȳ(u)/Ȳ(1) ≥ ρ := Ȳ(t)/Ȳ(1) > 0` on every later-level set, giving
   `∫_{u≥1+xᵢ}(1−K(1,u))dν ≥ ρ·Wᵢ`, which improves the deduction whenever
   `ρ > 1−B/W`.  At the leaf `1−B₀/W = 0.8232`, so a certified
   `ρ > 0.8232` (equivalently `∫₁ᵗ ds/P(s) < 0.195`) would help.  No
   inherited certificate bounds `ρ`: it requires controlling `P` on `[d,t]`
   up to the seller-top level `t`, which the box coordinates
   `(p,P,k,K,r,R,l,L)` do not constrain.  Derived and quantified, not
   claimed.

**Certification scope.**  Only the 7 boxes listed in §5 were tested, each
with its own C++-extracted `box_mass/box_x/box_w`, in an exact fixed-point
replica of the inherited `integral()`.  **Zero** of them pass with the valid
deduction.  No band-level or coverage claim is made.

## 1. Why the full-mass subtraction is invalid (exact)

startup-jumps §2 integrates the decay identity
`K(1+s,u) = 1 − exp(s/p)(1−K(1,u))` against the **full** low mass `b`.
The identity holds only for buyers still eligible at the comparison level
(`u ≥ 1+s`); for `u ≤ 1+s` the kernel is extended by zero
(`K(1+s,u)=0`), and the identity fails.  Counterexample, exact: take the
low measure to be a single atom of mass `b` at level `u=1`.  Then
`K(1,1)=K(1+s,1)=0`, so `Z(0)=Z(s)=0` and `B=0` is a valid upper bound.
The full-mass formula claims

```
Z(s) ≤ B − (exp(s/p)−1)·(b−B)₊ = −(exp(s/p)−1)·b < 0,
```

but `Z(s)=0`.  Violated for every `b>0`, `s>0`.  `verify_deduction.py`
Test 1 checks this deterministically for `b∈{1,6/5,2}`, `c∈{1/100,1/10}`
and finds 94/400 violations on random discrete instances (mass below
`1+s` contributes no decay but is subtracted).  The same test shows the
corrected form (certified later-level mass `W` instead of `b`) holds on all
instances (Test 2).  Consequently the 91% figure of startup-jumps §2.4,
which relies on the full-mass subtraction, is not evidence of coverage and
is not used here.

## 2. The valid deduction and its directed implementation

**Statement** (startup-jumps README last section; same mechanism as
WINDOW.md with the exponential factor retained).  On the startup hole
`P=p` is constant, so `(log Ȳ)'=−1/p` and for any buyer eligible at level
`1+a` (`u≥1+a`),

```
K(1,u) − K(1+a,u) = (exp(a/p)−1)·(1−K(1,u))
```

exactly (valid at `u=1+a` by continuity/zero extension).  The kernel is
nonincreasing in the comparison level, so for `s≥a` the drop by level `1+s`
is at least the drop by level `1+a`; off the eligible set the drop is
nonnegative.  With `a=min(s,x₀)`, `W≤ν({u≥1+x₀})`, `B≥Z(0)`:

```
∫_{u≥1+x₀}(1−K(1,u))dν ≥ W − Z(0) ≥ W − B,
Z(s) ≤ Z(0) − (exp(a/p)−1)(W−Z(0)) ≤ B − (exp(a/p)−1)(W−B)₊.
```

**Directed implementation** (`decay_valid.py`, modes `linear`/`exp`/`multi`),
replacing the C++ WINDOW line `slope -= md(dd(min(a,box_x),P), spare)`:

```
y       = dd(min(a,box_x),P)          # ≤ min(s,x₀)/p  (a = cell left endpoint)
factor  = el(y) − U                   # ≤ exp(y)−1 ≤ exp(min(s,x₀)/p)−1
slope  -= md(factor, max(0, box_w−B₀)) # md floors: subtraction rounded down
```

`el` is the inherited degree-16 Taylor lower bound on `exp` (all terms
nonnegative, every Horner step floored), so `el(y)−U ≤ exp(y)−1`; `dd`
floors, `P` is the upper `p`, and the cell **left** endpoint `a` is used
(the factor is nondecreasing in `s`).  For `y>2U` (outside `el`'s domain)
the implementation falls back to the linear factor `y`, which is still a
valid lower bound since `exp(x)−1≥x`.  The inherited INITIAL_RATIO
reduction is left unchanged (it uses `spare` stored before the WINDOW
subtraction).  Test 4 verifies exactly: `dd/md` floor, `du/mu` ceil, and
`el(y) ≤` the exact degree-16 Taylor sum on a 2001-point grid over `[0,2]`
(worst rounding loss 5.4e−9); `Taylor ≤ exp` is calculus (nonnegative
remainder for `y≥0`) and is sanity-checked numerically against `math.exp`.

At the leaf, per cell with `s≥x₀`: `B₀=0.319801629`, `(W−B₀)₊=1.489494212`,
`y=0.015992009`; linear subtraction `0.023820004` vs exponential
`0.024011488` (factor `el(y)−U=0.016120565` vs true `exp(y/U)−1=0.0161205656`)
— a ratio of **1.00804**, i.e. the valid refinement is worth ~0.8% of the
WINDOW subtraction.

## 3. Multi-threshold nested extension and the no-double-count check

For nested thresholds `0<x₀<…<xₘ` with certified masses
`Wᵢ≤ν({u≥1+xᵢ})` (nested sets force `W₀≥…≥Wₘ`), partition the later levels
into disjoint bands `Eᵢ={1+xᵢ≤u<1+xᵢ₊₁}`.  On `Eᵢ` every buyer is eligible
at `1+aᵢ`, `aᵢ=min(s,xᵢ)`, so its drop is `≥cᵢ(1−K(1,u))` with
`cᵢ=exp(aᵢ/p)−1`.  Summing over disjoint bands and applying summation by
parts to `Jᵢ:=∫_{u≥1+xᵢ}(1−K(1,u))dν` (with `Jᵢ≥(Wᵢ−B)₊`):

```
drop = Σᵢ ∫_{Eᵢ} drop dν ≥ Σᵢ cᵢ(Jᵢ−Jᵢ₊₁)
     = c₀J₀ + Σ_{i≥1}(cᵢ−cᵢ₋₁)Jᵢ
     ≥ c₀(W₀−B)₊ + Σ_{i≥1}(cᵢ−cᵢ₋₁)(Wᵢ−B)₊.
```

The differences `cᵢ−cᵢ₋₁` (not the raw `cᵢ`) are what prevent double
counting: a buyer in several nested sets is charged only the increment of
the factor.  Test 3 verifies exactly on 578 random instances that this form
(and `Z(s) ≤ B − form`) never exceeds the true drop, while the naive
`Σᵢcᵢ(Wᵢ−B)₊` overcounts in 8/600 instances (e.g. all mass above the
deepest threshold is charged `Σcᵢ` instead of `cₘ`).  The directed
implementation bounds `cᵢ` below by `el(yᵢ)−U` and `cᵢ₋₁` above by
`mu(yᵢ₋₁,phi(yᵢ₋₁))` before differencing, so each increment is a true lower
bound; with the single actual certificate `[(box_x,box_w)]` mode `multi`
reproduces mode `exp` exactly (asserted in `decay_valid.py leaf`).

**Availability.**  Only one threshold is certifiable from the inherited
machinery at the seam: `box_x` (TANGENT_PRICE's iterated `x₀`, from
first-level occurrence values `≥c₁` by THREE_LIVE) with `box_w` (HARMONIC
first-level mass floor).  No deeper-level mass certificate exists:
SECOND_LAYER.md bounds a second-level *score* `N`, not a mass at a deeper
level, and warns that adding prefix corrections to `N` could double count
second-level nodes.  The multi-threshold form is therefore implemented and
verified but has no second certificate to consume at the seam.

## 4. Finite-horizon eligible-kernel ratio: what would be needed

All low levels lie in `[1,t]` with `t<S≤54` (BRIDGE §1), a genuinely finite
horizon.  Since `Ȳ` is nonincreasing, for any later-level set
`Fᵢ={u≥1+xᵢ}`:

```
∫_{Fᵢ}(1−K(1,u))dν = ∫_{Fᵢ} Ȳ(u)/Ȳ(1) dν ≥ ρ·Wᵢ,   ρ := Ȳ(t)/Ȳ(1) > 0,
```

so the deduction's `(Wᵢ−B)₊` can be raised to `max((Wᵢ−B)₊, ρWᵢ)`, and the
eligible-kernel ratio `K(1+s,u)/K(1,u)` on eligible buyers is correspondingly
bounded via `K(1+s,u) = 1−exp(s/p)(1−K(1,u)) ≤ 1−exp(s/p)·ρ`.  This helps
only when `ρ > 1−B/W`; at the leaf `1−B₀/W = 0.8232`.  Instantiating it
requires a certified lower bound on `ρ = exp(−∫₁ᵗ ds/P(s))`, i.e. an upper
bound on `∫₁ᵗ ds/P(s)`, which needs control of `P` on `[d,t]` up to the
seller-top level `t`.  The box coordinates do not constrain `t` or `P`
beyond the hole (only `P≥p−(z−d)` from 1-Lipschitzness, which diverges), and
no inherited note certifies such a bound (grep over `continuous/global` and
`unified-k/wave3/teamB_localization` found none).  Derived and quantified;
not instantiated, not claimed.

## 5. Exact/directed tests near the reported seam

All tests use the exact fixed-point replica of the inherited `integral()`
(same primitives and rounding as `generated_source.cpp`), N=2048 unless
noted, scale `U=10⁹`.

**Leaf box** (startup-jumps §1.3 extract; `r=0, R=2195`):

| mode | N | early-stop | full-sum gap |
|---|---:|---|---:|
| linear (C++ baseline) | 2048 | fail @1869 | 353,425 |
| exp (valid) | 2048 | fail @1870 | 350,354 |
| linear | 4096 | fail @3739 | 353,456 |
| exp | 4096 | fail @3740 | 350,336 |
| linear | 8192 | fail @7476 | 355,037 |
| exp | 8192 | fail @7479 | 351,972 |

The linear full-sum gap 353,425 reproduces startup-jumps §2.4 exactly
(replica validation).  `multi` with the single actual certificate equals
`exp` exactly at every N (asserted).

**Pointwise r threshold** (diagnostic: leaf box params held fixed,
`R=r+2195`, binary search, N=2048): linear `r*≈0.00139494` (reproduces
startup-jumps §1.4 exactly), exp `r*≈0.00138102`.  In the real checker `r`
is pinned near 0 by the domain constraints (leaf `R=2195`), so this sweep
is a diagnostic of the integral test only, not a reachable configuration.

**Neighbor boxes with real per-box certificates.**  `extract_neighbor_boxes.py`
builds the inherited verify_98 source in memory (read-only), restricts to
the `[30,32]` band, and runs a grid of 96 `prove()` calls over sub-boxes
around the seam (`p∈[20.95,20.99]`, `k∈[0.430,0.432]`, `r∈[0,2200]` fixed
units, `l∈[0.387,0.390]`), printing every box that reaches the depth-68
integral call with its post-update coordinates, `box_mass/box_x/box_w`,
`beta`, final price/error, and the C++ deep result.  6 unique boxes were
extracted; the replica's linear mode matches the C++ deep result on all 6
(6/6).  Tested with the valid deduction:

| p | k | r | l | box_mass | box_x | box_w | C++ deep | linear | exp | lin gap | exp gap | gain |
|---:|---:|---:|---:|---:|---:|---:|:---:|:---:|:---:|---:|---:|---:|
| 20.970000 | 0.430500 | 0 | 0.389000 | 1.936111 | 0.335846 | 1.809428 | fail | fail | fail | 200,616 | 197,508 | 3,108 |
| 20.970000 | 0.430500 | 1.1e-6 | 0.389000 | 1.936113 | 0.335847 | 1.809422 | fail | fail | fail | 200,269 | 197,176 | 3,093 |
| 20.960000 | 0.431000 | 0 | 0.389000 | 1.937195 | 0.335790 | 1.810354 | fail | fail | fail | 173,022 | 169,926 | 3,096 |
| 20.960000 | 0.431000 | 1.1e-6 | 0.389000 | 1.937197 | 0.335791 | 1.810349 | fail | fail | fail | 172,681 | 169,563 | 3,118 |
| 20.950000 | 0.431500 | 0 | 0.389000 | 1.938282 | 0.335736 | 1.811283 | fail | fail | fail | 145,387 | 142,273 | 3,114 |
| 20.950000 | 0.431500 | 1.1e-6 | 0.389000 | 1.938283 | 0.335738 | 1.811277 | fail | fail | fail | 145,060 | 141,949 | 3,111 |

(full data in `neighbor_results.json`; gaps are full-sum, N=2048, no early
stopping).  The exp-mode gain is ~3.1k units per box against linear gaps of
145k–201k, so **no tested box flips**.  Together with the leaf: 7 actual
boxes tested, 0 pass with the valid deduction.

## 6. Reproduction

```sh
cd unified-k/general-lab/startup-decay-valid

python3 -B verify_deduction.py          # exact Fraction verification (Tests 1-4)
python3 -B decay_valid.py leaf          # leaf box, linear vs exp vs multi, N sweep
python3 -B decay_valid.py rsweep        # pointwise r threshold, linear vs exp
python3 -B extract_neighbor_boxes.py    # C++ grid extraction near the seam (~80-120s)
python3 -B decay_valid.py neighbors     # per-box tests + replica validation
```

`extract_neighbor_boxes.py` needs `clang++` and writes its temporary build
inside this directory; it reads but never edits the inherited drivers.

## 7. Files

- [README.md](README.md) — this note.
- [verify_deduction.py](verify_deduction.py) — exact `Fraction` verification:
  full-mass invalidity (counterexample + random violations), valid
  single-threshold deduction, multi-threshold no-double-count (summation by
  parts vs naive overcount), directed-rounding soundness of `dd/md/mu/du/el`.
- [decay_valid.py](decay_valid.py) — exact fixed-point replica of the
  inherited `integral()` with `linear`/`exp`/`multi` WINDOW factors; leaf,
  r-sweep, and neighbor-box subcommands.
- [extract_neighbor_boxes.py](extract_neighbor_boxes.py) — read-only
  in-memory patch of the inherited generator; extracts real
  `box_mass/box_x/box_w` and deep-integral results for boxes near the seam.
- [neighbor_boxes.json](neighbor_boxes.json) — the 6 extracted boxes.
- [neighbor_results.json](neighbor_results.json) — per-box linear/exp
  results and replica-vs-C++ validation flags.
