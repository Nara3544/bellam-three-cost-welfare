# Reduction of finite staircase equality to inactive extremizers

Use an attaining adverse pair with k≥8 from continuous/ADJACENT,
normalizing the highest buyer to one. Write K=γ_k/(1−γ_k),
q=f₀ and n for the canonical prefix in units 1/(1−γ_k).
Full activation means n(θ₁(1))>0. Under the dependencies and interval protocol below, an
attaining pair with full activation implies γ_k=τ_D^(k).
The ORDER_SPLIT computation is complete. Its analytic and
implementation review remains outstanding.

1. By TOP_CONTACT §§1–4, every positive rank up to the last
   maximum of Y_i=F_i(1−c_i)/q has that maximum. This uses
   the strict low moment, prefix monotonicity and a block repair.
   If any lower suffix record exists, the first plateau contains
   at least two ranks by FIRST_GLOBAL.
2. TOP_FLOOR and SPLIT_JOINT confine the normalized cumulative
   gain preceding the first drop to (.03,.17) in original
   gain units divided by q. FULL_ORDER bounds the last decline
   and extends the repair to every block, so all Y_i are ordered.
   It gives strict raw increase through the last high cutoff
   U_m=c_{m−1} by the terminal tie. All nonroot values in
   the raw high-score tree lie in that interval.
3. If a strict drop remains, choose the first one. Varying the
   entire preceding plateau either way gives its zero adjoint
   sum. Raising only the first lower profit keeps the order,
   giving a nonpositive adjoint there. The two-sided variation
   of its hazard is ORDER_ROWS. ORDER_SPLIT combines these
   necessary conditions. All 30 slices of its closed box cover
   rejected (12523262 outer nodes), excluding this case.
4. Hence all positive profits coincide. With s=1−Y₁, full
   activation implies s>0, and c₁<1 gives s<1. The normalized
   seller has a_i=f_i/F_i in (0,1) and c_i=1−(q/F_i)(1−s).
   The tight high score equals the raw score since every
   descendant is on the increasing prefix [s,U_m]. Thus by
   ../../prover/DIAGONAL_TELESCOPING.md,
   0=1−S_raw=B_k−K L_k with L_k>0. Consequently K≥K_D^(k).
   The staircase upper bound gives the reverse inequality.

This route does not use GAP_CONTACT's additional contact
conclusion, HYBRID_BOX's local subdivision result, or the
earlier large-k switch analysis. It does use the scalar
derivations specifically cited in the component notes.

The activation results cover the following ranges, conditional
on the unrestricted theorem and the dependencies in those notes.

| Costs | Activation argument |
|---|---|
| 110–116 | JOINT_RECIPROCAL |
| 117–128 | PROJECTED_MASS with LIVE_GAP |
| 129–133 | ROOT_REFRESH |
| 134–143 | PREFIX_MEAN with SLOPE_TRIALS |
| 144–149 | SHORTER_FLOOR |
| 150–156 | ADAPTIVE_BINS |
| 157–163 | LOCAL_DENOMINATOR |
| 164–165 | CUBIC_CHORD with INTERIOR_TANGENT |
| 166–172 | INTERIOR_TANGENT |
| 173–181 | ABOVE_COST |
| 182–190 | INITIAL_RATIO |
| 191–201 | QUARTER_PROJECTED |
| 202–213 | REFINED_PROJECTED |
| 214–226 | DUAL_GAP (sharper integral) |
| 227–241 | OVERLAP |
| 242–258 | SECOND_LAYER |
| 259–300 | WINDOW |
| 301–328 | TANGENT_PRICE |
| 329–400 | FINITE_PRICE |
| 401–600 | COUPLED_PRICE |
| 601–900 | SHIFT_PRICE |
| 901 and above | WIDER_PRICE and the larger-count results it cites |

This leaves inactive extremizers for 8≤k≤109 in the stated
range. A finite grid regression or a partial set of slices is
insufficient for step 3.

Run `python3.12 -B replay_activation.py` for paired integral
replays of the windows from 110 through 300. A single lower
endpoint restricts the replay to that window. The optional
`--logs CPP PYTHON` compares existing transcripts only.
The implementations share generated inequalities and parameters.
Agreement checks arithmetic and coverage, not the analytic
derivations. The earlier dependencies, including UPPER406, UPPER407 and UPPER408,
must be checked separately.
