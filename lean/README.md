# Bellam, three seller costs: the analytic premises of Proposition 11

> **Update (branch `lean-end-to-end-three-cost`).** The economic reduction is now
> formalized as well; see [END_TO_END.md](END_TO_END.md) and `Bellam3.guarantee3_eq`.
> The description below is the original scope of `BellamThree.lean`.

This is a Lean 4 proof of the three inequalities required by Proposition 11 in
[arXiv:2612.03036v2, Appendix B.2](https://arxiv.org/html/2612.03036v2#A2).
It is an independent research artifact, not a peer-reviewed publication.

## What the result says

The main theorem is `Bellam3.prop11_premises` in `BellamThree.lean`:

```lean
theorem prop11_premises :
    (∀ A B c : ℝ, Seller A B c → N A B c Lstar 1 ≤ 1) ∧ Nine Lstar ∧ Ten Lstar
```

- `Seller A B c` means exactly $0<A<B<1$ and $0<c<1$; the seller's costs
  are $0,c,1$ with probabilities $A,B-A,1-B$.
- `Lstar` is the supremum of the loss fraction $\lambda_h(F)$ in Appendix B.2
  over its family with $w=g(h)>0$. This is an exact real number, not a rounded
  decimal. We prove nonemptiness using an explicit seller and bound all family
  members from above. The welfare constant is $1-\mathrm{Lstar}$.
- `N` is the left-branch formula and the real supremum of the interior
  constraints in the paper, including the maximum with the mass at $c$.
  The implementational extension to $y>1$ is never needed by the target.
- `Nine` and `Ten` are statements (9) and (10), for $1<v\le h$ and $v>h$,
  respectively. These are quantified over **all** eligible real values, not a grid.

A second theorem, `Bellam3.sharp_analytic_test`, also proves that
$\rho_3=\inf_F(1-\lambda_h(F))=1-\mathrm{Lstar}$, that $0<1-\rho_3<1$,
and that **every real loss parameter satisfying (9) must be at least
$1-\rho_3$**. The latter follows directly from the boundary family and does
not assume that its low mass is active: replacing each positive part by
its untruncated affine input gives a lower bound.

The result discharges the entire **analytic hypothesis** of Proposition 11.
The paper's reduction from the economic problem to those hypotheses, including
the reserve-distribution argument, payoff/tie conventions, upper-bound family,
translation/rescaling and buyer-distribution averaging, is **not formalized here**.
Invoking Proposition 11 as a mathematical result is a separate, human-checkable
step. The theorem does not certify a decimal optimizer, uniqueness, general $k$,
or the unrestricted-support conjecture. The number is about social welfare,
not trade probability, revenue, or gains from trade.

## Reproduce

Install Git, Bash, and [Lean via elan](https://lean-lang.org/install/).
A network connection is needed to fetch the pinned public dependencies and
the mathlib binary cache. From a fresh copy of this directory:

```bash
bash verify.sh
```

The script prints the toolchain versions, obtains the mathlib cache for just
the imports needed here, runs `lake build BellamThree`, and runs a separate
`lake env lean Audit.lean` to print the statement, definitions, and axioms.
The toolchain is Lean **4.24.0**; mathlib is pinned to
`f897ebcf72cd16f89ab4577d0c826cd14afaafc7` (v4.24.0). All transitive Git
commit hashes are pinned in `lake-manifest.json`. No compiled objects,
external decision scripts, Python libraries, or floating-point computations
are needed in the repository.

If a full mathlib Git clone is slow, the following optional, **fresh-copy only**
preparation pins a shallow checkout of the same source before running the script:

```bash
mkdir -p .lake/packages
git clone --depth=1 --branch v4.24.0 https://github.com/leanprover-community/mathlib4.git .lake/packages/mathlib
test "$(git -C .lake/packages/mathlib rev-parse HEAD)" = f897ebcf72cd16f89ab4577d0c826cd14afaafc7
bash verify.sh
```

The final diagnostic must be:

```text
'Bellam3.prop11_premises' depends on axioms: [propext, Classical.choice, Quot.sound]
```

These are the standard Lean foundations. There are no project axioms, no
unproved placeholders and no native decision oracle. The explicit integer
tensor checks use `decide +kernel`. Package versions and actual verification
output are in `VERIFICATION.txt`; `SHA256SUMS` hashes the included files apart
from the checksum list itself. Use `sha256sum -c SHA256SUMS` or
`shasum -a 256 -c SHA256SUMS` to check them.

## Proof map

1. **Definitions and extremal family.** `BellamCore.lean`, `Seller`, `T`,
   `psi`, `N`, `Nine`, `Ten`, `loss`, `Family`, `Lstar`.
   The scaled variable is $K=(1-\lambda)/\lambda$.
   The witness $A=5/8, B=3/4, c=52/87, v=64/29$ proves
   $\lambda_\star\ge6825/45478$, hence $0\le K_\star\le17/3$.
2. **Mass and boundary.** `shading_sos` supplies a polynomial sum of
   nonnegative terms, `N_le_one` bounds the real supremum, and
   `boundary_of_star` uses the defining family bound whenever $N(w)>0$.
   A separate estimate covers the truncated branch. `Boundary.ten` reduces
   the high-buyer range to the boundary after lowering the middle cost.
3. **Interior.** `local_point` and `sup_charge` treat every inner candidate
   individually. They do not assume that a supremum occurs at the right
   endpoint. `scaled_interior` reduces to the extremal allowed top cost.
   `main_scaled` splits the two low masses at their truncation thresholds.
   `ms_ipoly_nonneg_six` handles the inactive branch with exact sum-of-squares
   identities and nonnegative factors. `diagonal` anchors the active branch
   at $t=1$ using the family inequality. `prop11_of_active` records that
   the one remaining obligation is `Gcert Kstar`.
4. **Active branch.** `BernBase.lean` defines integer tensors of size
   $6\times4\times5\times4$ and Bernstein evaluation over the reals.
   The four coordinates have degrees $(5,3,4,3)$. The two endpoint tensors
   represent $3240 G_0$ and $3240 G_{17/3}$ exactly, as proved by
   `eq0` and `eq17` in `BernIdentity.lean`. `mix_eq` checks affine interpolation.
   All subdivisions are explicit midpoint identities with positive scaling.
5. **Finite certificate.** `BernBoxes.lean` proves 30 leaves: 23 certify
   nonnegative coefficients, and 7 certify that in each cubic fiber the
   endpoint coefficient is a minimum. The latter is sufficient by
   nonnegativity of the Bernstein basis; no derivative assertion is needed.
   `split_t` passes the common endpoint through the right child first and
   then through the left. The explicit split tree in `all_boxes` proves
   coverage. Lean checks both endpoint tensors in every leaf.
6. **Conclusion.** `BellamThree.lean` derives `gcert_star` from
   `active_of_boxes` and `all_boxes`, then obtains the main theorem. `nine_forces_star` proves analytical necessity.
   For a fast manual audit of definitions, start with `Audit.lean`.

