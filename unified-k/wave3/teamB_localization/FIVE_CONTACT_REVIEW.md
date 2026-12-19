# Review of FIVE_CONTACT.md, verify_five_general.cpp, verify_five_pair.cpp

Independent audit against JOINT_GAIN.md and CONTACT_MEAN.md.
Checker: mistral-5-0-flash (review sub-agent). No git operations.

## Constants

All finite coefficients for n=5 live ranks verified against their/sources:

| Coefficient | Four-rank value | Five-rank value | Source | Status |
|---|---|---|---|---|
| Score triangle (n+1)/(2n) | 5/8 | 3/5 | SPARSE_FLOW D* replacement C(r+1)/(2rL) | Correct |
| Pair estimate (n−1)/(2n), avgP | 3/8 | 2/5 | LIVE_JENSEN P=A(n−1)a²/(2nz) | Correct |
| Pair estimate (n−1)/(2n), second D | 3/8 | 2/5 | SHARED_RECORD preceding gain product sum (N−1)a²/(2N) | Correct |
| Rectangle correction 1/(2n) | 1/8 | 1/10 | PREFIX_FLOW first-level bound [I+s²/(2M(A+M))]²/(2n) | Correct |
| FINITE_GAIN c₅ | 4/39 (c₄) | 351/2720 | Recurrence h_n=(n−2)/(2(n−1)), c_n=h_n²/[4(h_n−c_{n−1})]; independently recomputed c₃=1/16, c₄=4/39, c₅=351/2720 | Correct |
| FINITE_GAIN D₅ | 1/16 (D₄) | 2/25 | Maclaurin D_N=binom(N,3)/N³; binom(5,3)/125=10/125=2/25 | Correct |
| G term denominator | 64R+39a | 8775R/2+2720a | A·c₅·D₅·a³/(R·c₅+D₅·a) cleared to 351Aa³/(8775R/2+2720a); algebra verified | Correct |
| Hazard cap a | 4p | 5p | n=5 live ranks | Correct |
| C exponent | (1−p)⁻⁴ | (1−p)⁻⁵ | p=1−C^(−1/5) | Correct |
| JOINT_GAIN recurrence | m≤4 | m≤5 | One root-child excess term per live rank beyond the first | Correct |

The phrase "both pair estimates" for (n−1)/(2n)=2/5 is accurate: the
coefficient appears in avgP (LIVE_JENSEN joint bound) and in the second
D=1−μ+2Z/5−Z/a (SHARED_RECORD first-level weight bound via RECORD_CAP).
Both trace to preceding-pair sum bounds.

## Interval directions

The lo/hi padding (4 unit roundoffs + 2⁻¹⁰⁰⁰) and the signed-product
four-corner rule are identical to the inherited verify_four_joint.cpp
conventions. The critical rejection predicate

    done() = (C+(d0+mu)*W).l > (K*G+N*(1−Q)*pos(z−Q*first*W)).h

uses the lower endpoint on the left and the upper endpoint on the
right, which is the correct direction for a conservative exclusion.
Spot checks on C=(1−p)⁻⁵ (interval division with positivity guard),
the Q≤C·69/200 rejection (Q.h vs (C·69/200).l), the r≤1/4 guard
(rat.l>0.25), and the square-root roundings (hi(sqrt(...)) for upper,
lo(sqrt(...)) for lower) all use endpoints in the safe direction.
No direction violation found.

## Two-rank mean (l=2 section)

The derivation chain was independently verified:

1. Parent inequality at rank 1 (CONTACT_MEAN): (P−Q)ȳ≤Q(c−T̄), hence
   w=1−P≥1−Q−Q(c−T̄)/ȳ, so w≥u where u=[1−Q−Q(c−T̄)/ȳ]₊. Valid.
2. Parent inequality at rank 2 (P₂=1 for l=2): b−c≥[(1−Q)ȳ−Q(c−T̄)]₊=uȳ.
   Valid.
3. μ=(P−Q)c+(1−P)b=(1−Q)c+w(b−c)≥(1−Q)c+u(b−c)≥(1−Q)c+u²ȳ.
   Both steps valid (w≥u with b−c≥0; b−c≥uȳ).
4. "Middle expression increases with c because u≤1−Q": for fixed u,
   ∂/∂c[(1−Q)c+u(b−c)]=(1−Q)−u≥0. The code replaces c by a lower
   bound `first` and u by a lower bound `u.l`. Since f(c,u) is
   increasing in both arguments when u≤1−Q (and b≥c), the substitution
   is sound. The residual case u_true>1−Q (possible only if c<T̄) is
   handled: then LHS≥(1−Q)b and RHS≤(1−Q)b, so the inequality still
   holds. The code's u.l≤1−Q always (loss≥0 by pos()).
5. "Doubles the generic contact correction": CONTACT_MEAN gives
   μ≥(1−Q)c+u²ȳ/2 (factor 1/2); the l=2 chain gives μ≥(1−Q)c+u²ȳ
   (factor 1). Correct.
6. Crossing value c+(b−c)/w: equals (b−cP)/w. Under the interpretation
   that rank-1 profit is P(v−c) and rank-2 profit is (v−b), the
   crossing P(v−c)=v−b gives v*=(b−cP)/w=c+(b−c)/w. The condition
   v*<1 is equivalent to b<1−P(1−c), which is exactly "second bid
   strictly beats first at v=1" (from JOINT_GAIN). Algebra confirmed.

Code difference between the two checkers is exactly one line:

    general: mu = max(mu, (1−Q)*first + sq(u)*y.l/2)      // generic u²ȳ/2
    pair:    mu = max(mu, (1−Q)*first + u.l*pos(b−first))  // l=2 middle bound

This matches the document's description. The pair checker's stronger
bound is valid only under l=2; the document correctly states this is
automatic at k=8 with five live ranks by JOINT_GAIN (seven positive
costs, l≤2; WEIGHTED_PENALTY excludes l=1).

## Coverage

| Checker | Q interval | Decimal |
|---|---|---|
| SEPARATION | Q≤117/200 | Q≤0.585 |
| verify_five_general | [37/64, 3/4] | [0.578125, 0.75] |
| verify_five_pair | [3/4, 49/64] | [0.75, 0.765625] |

37/64=0.578125 < 117/200=0.585, so SEPARATION and the general checker
overlap; their union covers (−∞, 3/4] with no gap. The pair checker
abuts at 3/4 and extends to 49/64. For l=2 the union is (−∞, 49/64],
hence Q>49/64. The document's claim "This does not yet exclude the
seller" is correct since 49/64<1.

Initial box containment verified:
- p∈[1/32, 1/4]: derived bounds are p≥1/(5L)=25/693≈0.0361>1/32 and
  p<1−(69/200)^(1/5)≈0.1917<1/5<1/4. Box contains the feasible range.
- b∈[0, 19/64]: SPARSE_FLOW gives b<29/100=0.29<19/64≈0.2969. Box contains.
- Δ∈[0,1]: Δ≤5p<1. Box contains.

## Replay

Both checkers compiled with the flags on their first lines
(clang++ -std=c++17 -O3 -ffp-contract=off) and reproduced the
documented counts exactly:

- verify_five_general.cpp: PASS 3726085 (12.2s) — matches document.
- verify_five_pair.cpp: PASS 9007563 (28.3s) — matches document.

No unresolved boxes; neither run hit the width guard.

## Objections

1. **Minor: initial p box upper bound is loose.** The document derives
   p<1/5=0.2 but the box uses 1/4=0.25. Conservative (safe) but causes
   redundant subdivision in p∈(0.2, 0.25]. Not a correctness issue.

2. **Minor: general checker Q lower bound overlaps SEPARATION.**
   The box starts at 37/64≈0.578 but SEPARATION already excludes
   Q≤117/200=0.585. The overlap [0.578, 0.585] is re-verified
   redundantly. Safe but could be tightened to start at 117/200.

3. **Minor: fourth-root estimates omitted without replacement.**
   verify_four_joint.cpp contains a `for(double shift:{0.,.015625,...})`
   loop computing fourth-root W estimates; this is absent from both
   five-rank checkers. FIVE_CONTACT.md acknowledges this ("The optional
   fourth-root estimates are omitted"). The five-rank checkers are
   weaker per-box than the four-rank one, but both still achieve PASS
   on their target intervals, so the omission does not affect the
   conclusions.

4. **Minor: crossing-value interpretation not stated.** The formula
   c+(b−c)/w is correct only under the specific profit interpretation
   P(v−c) vs (v−b); the document does not state this explicitly. The
   formula is motivational and does not enter the code.

No objection rises to the level of a correctness defect. All constants,
interval directions, the two-rank mean substitution, coverage, and
replay counts check out.

## Verdict

**PASS.** FIVE_CONTACT.md, verify_five_general.cpp, and
verify_five_pair.cpp are consistent with JOINT_GAIN.md and
CONTACT_MEAN.md. All n=5 coefficient substitutions are correct, the
l=2 stronger mean bound is mathematically sound and correctly
implemented, interval coverage is gap-free, and both checkers replay
to their documented PASS counts. The conclusions Q>3/4 (general,
any l) and Q>49/64 (k=8, l=2) are supported.
