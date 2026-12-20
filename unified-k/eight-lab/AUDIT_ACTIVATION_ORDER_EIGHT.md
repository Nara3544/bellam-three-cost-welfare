# Audit of activation order and the ordered completion at eight costs

## Scope and verdict

Reviewed the eight-lab README section “Full activation and the last strict
split”, ACTIVE_EIGHT §4, and the exact definitions in TAIL_MOTION,
SPLIT_JOINT, TERMINAL_GLOBAL, TOP_CONTACT §5, FULL_ORDER, and UNIFORM.
ATTAINMENT was used for the attained-odds feasibility hypotheses. I did not
replay ORDER_SPLIT, ORDER_ROWS, the earlier TOP_CONTACT audit, or the large
interval certificates.

| Question | Verdict |
| --- | --- |
| Which last-split index proof is correct? | The new README suffix-max proof is correct. ACTIVE_EIGHT §4’s residual O1 is closed by the singleton-block property and an off-by-one correction. |
| Is the completed prefix ordered? | Yes, weakly. ACTIVE_EIGHT’s “strictly decreasing” wording is false when consecutive singleton blocks tie, but weak order is what FULL_ORDER uses. |
| Does the SPLIT_JOINT prefix cap apply? | Yes, to the ranks above the completed terminal level; those ranks are unchanged and lie strictly before the last split. The same set bounds the actual repaired seller. |
| Are the mean and end-rank directions correct? | Yes: completed mean ≤ actual repaired mean ≤ original mean < qKs, and the repaired end cost equals the original c_r exactly. |
| Is prefix-only slope enough for the repair’s low debit? | Yes. Every differentiated debit argument is at most c_r, and larger low buyer values use only the global envelope bound. |
| Earliest remaining internal gap | The literal final claim of raw/envelope agreement through c_m is not established by the cited endpoint statements, which stop at U_m. Under the final tie, U_m=c_{m−1}<c_m. This does not block the repaired-block contradiction, whose arguments stop by c_r≤U_m. |

No counterexample to the new suffix-max lemma or to the repaired-block
completion transfer was found. The remaining issue above is a
proof-completeness/domain gap, not a demonstrated falsehood.

## 1. The last-split index logic

Use one-based ranks 1,…,m and define

    Z_i = max_{h≥i} Y_h,       Z_m = Y_m.

TAIL_MOTION’s strict split at j≥2 is exactly

    Y_{j−1} > max_{i≥j} Y_i = Z_j.

Since Z_{j−1}=max(Y_{j−1},Z_j), this is equivalent to

    Z_{j−1} > Z_j.

Thus strict splits are precisely the strict drops of the nonincreasing
suffix-max sequence. If j* is the last strict split, every later potential
split is an equality, so

    Z_{j*}=Z_{j*+1}=…=Z_m=Y_m.

The equality at i=j* is essential. ACTIVE_EIGHT’s A2 stated constancy only
for later starting indices and its proof then lost track of rank j*.
SPLIT_JOINT’s prefix is exactly

    t = Σ_{0<i<j*} z_i,       z_i=f_i(1−c_i)/q=a_iY_i;

it does not include rank j*.

Now let [p,r] be the first nonsingleton TERMINAL_GLOBAL block and put

    y=Y_r=Z_p.

The block ends at the first maximizer of its remaining suffix. Every block
before p is a singleton, hence for every i<p,

    Y_i=Z_i.

Define the completed profits by

    Y^_i = Y_i for i<p,       Y^_i = y for i≥p.

For i<p−1, Y^_i=Z_i≥Z_{i+1}=Y^_{i+1}; at the seam,
Z_{p−1}≥Z_p=y; and the completed tail is constant. Therefore the completed
profile is weakly decreasing. Consecutive singleton blocks can tie, so the
strict chain in ACTIVE_EIGHT §§0 and 4 is not valid in general.

If Y^_i>y, then i<p and Z_i>Z_p. If i≥j*, the last-split identity gives
Z_i=Y_m≤Z_p=y, a contradiction. Consequently

    {i:Y^_i>y} ⊆ {i:i<p and i<j*}.

All ranks in this set are unchanged by the repair and completion. Their
normalized gain is therefore at most the original SPLIT_JOINT prefix t.
In FULL_ORDER’s x-normalized units this is at most

    t/x < (17/100)(1/x) = .17(1+r_x),     r_x=1/x−1.

There is no need to reapply SPLIT_JOINT to the repaired or completed seller;
the numerical bound is imported on an unchanged subset of original ranks.
The actual repaired seller has the same above-y set: its block is raised to
y and every later actual profit is at most y, so the cap applies to it too.

If there is no strict split, all Z_i equal Y_m. Since x=Y_1=Z_1, one has
x=Y_m and y=x; the completed profile is constant and the above-y set is
empty, exactly as the README states.

### Resolution of ACTIVE_EIGHT O1

The residual subcase was p>j* with Y_{j*}>y. It cannot occur:

* p>j* implies y=Z_p=Y_m;
* j*<p, so rank j* belongs to the singleton prefix and Y_{j*}=Z_{j*};
* the last-split identity gives Z_{j*}=Y_m.

Hence Y_{j*}=y, not Y_{j*}>y. Rank j* is tied at the terminal level and is
charged with that level, not omitted from the analysis. FULL_ORDER_REVIEW’s
proposed surviving hole scenario fails for the same reason: ranks before p
are singleton suffix maxima, and all later holes are filled by the
completion.

## 2. Original, repaired, and completed sellers

Write O for the original seller, R for the actual repaired seller, and C for
the ordered completion. With z_i=1−yP_i on the repaired block,

    c^R_i = c_i for i<p or i>r,       c^R_i=z_i for p≤i≤r,
    c^C_i = c^R_i for i≤r,            c^C_i=1−yP_i for i>r.

The following points check out.

### Mean order and activation

For p≤i<r, the first-maximizer convention gives Y_i<y, so z_i<c_i; at i=r,
z_r=c_r. Thus repair only lowers costs and M_R≤M_O. For i>r,
Y_i≤Z_p=y, hence

    1−c^R_i=P_iY_i≤P_i y=1−c^C_i,

so c^C_i≤c^R_i and M_C≤M_R. Therefore

    M_C≤M_R≤M_O.

Original full activation at θ_1(1)=s=1−x gives M_O/q<Ks. Repair and
completion preserve masses and x, so

    d_C:=M_C/q≤d_R:=M_R/q≤d_O:=M_O/q<Ks.

All three sellers consequently satisfy the strict active condition. Their
costs remain distinct: weak ordered profits and strictly decreasing P_i
give strictly increasing completed costs, while the repaired seller joins
the unchanged original suffix at z_r=c_r.

ATTAINMENT’s attained-odds argument, together with the finite-seller
alternative, supplies the global canonical-test bound for these feasible
at-most-eight-cost variations. In particular the repaired/completed
envelope is bounded by K+1 in TOP_CONTACT’s scaling. ATTAINMENT does not
itself exclude the inactive branches or review ACTIVE_REDUCTION; those
remain external dependencies of the global milestone chain.

### End-rank matching and the hybrid recursion

Because y=Y_r=(1−c_r)/P_r,

    z_r=1−yP_r=c_r

exactly. For every later actual rank i>r, c^R_i=c_i>c_r. For every later
completed rank,

    c^C_i=1−yP_i>1−yP_r=c_r

because P_i<P_r and y>0. Thus, for v≤c_r, later ranks have no positive gain
in either R or C. The two sellers have identical masses and costs through r,
and therefore identical E(v), feasible positive bids, and child arguments on
that prefix.

They do not have identical raw score functions if their means differ. The
valid statement is the one in FULL_ORDER’s review clarification: the prefix
is identified with a **hybrid recursion using the repaired mean**, not with
the completed score values verbatim. Later actual costs enter that prefix
recursion only through d_R.

The mean directions in the slope estimates are consistent with this hybrid
induction:

* the base slope d/v² is positive and strict activation holds for d_R;
* the adverse term containing K b₀/(δV) decreases as δ increases, so using
  the smaller completed mean is conservative for that upper debit estimate;
* the derivative upper bound (14) used for earlier children is independent
  of the mean once the induction hypothesis holds;
* the covariance credit uses n(t_j)≥K(V−r_x)/V, which follows from the
  actual repaired activation δ_R≤K r_x;
* the normalized-gain upper bound used for the δ lower update is largest for
  the completed tail, since completion raises every later actual profit to
  y. Hence it also bounds the actual repaired gain sum.

No reversed mean inequality was found. What would be invalid is simply
copying n_C or its increments into R; FULL_ORDER must use, and its
clarification says it uses, n_R in the actual credit/debit comparison.

## 3. Clipping, running maximum, and prefix-only low debit

On any proved prefix, strict active initialization and the positive endpoint
slopes give a nonnegative, nondecreasing raw recursion. The canonical
envelope’s zero clipping and running maximum therefore introduce no change
on that prefix. Concavity follows by the same segment induction. This is
sufficient for TOP_CONTACT §§3–5:

* the moving argument satisfies t*≤t≤c_r=z_r;
* all high-credit evaluations and all derivatives used in the low-debit
  integral lie in that proved prefix;
* for a larger low buyer value v>c_r, the aggregate first line uses only
  the global envelope bound and 0≤U(v)≤U(1), not a tail slope or a tail
  raw/envelope identification.

The buyer, and hence its strict low moment L<1, is fixed throughout the
repair. The high credit and low debit use the same actual repaired
increments Δ_i. A nonsingleton block has a positive moved distance and
nondegenerate repaired cells; strict prefix increase gives positive
increments, so the final comparison remains strict.

The final-rank edge case also checks. TERMINAL_GLOBAL gives
Y_{m−1}=Y_m. A nonsingleton block cannot end at m: if p<r=m, then m−1 lies
in the same block and has the same profit Y_m=y, so the first maximizing end
would be m−1 rather than m. Therefore r≤m−1. Moreover,

    U_m=1−P_{m−1}Y_m=1−P_{m−1}Y_{m−1}=c_{m−1},

and hence c_r≤c_{m−1}=U_m. Thus even UNIFORM’s stated last endpoint U_m
covers every differentiated argument in the repaired-block debit.

## 4. Earliest remaining internal gap: the last cell through c_m

FULL_ORDER’s opening claim and ACTIVE_REDUCTION step 2 state raw agreement,
respectively strict raw increase, through the final seller cost c_m.
However, ENDPOINT defines its monotonicity domain as [s,U_m], and UNIFORM’s
ordered-strip estimates name c_i “or the last endpoint U_m”. Under the final
tie,

    U_m=c_{m−1}<c_m=1−P_mY_m.

The new suffix-max lemma and the repaired-block transfer do not themselves
prove the positive left endpoint slope at c_m or running-max agreement on
(c_{m−1},c_m]. If FULL_ORDER’s phrase “the same segment induction” is
intended to include that endpoint, the c_m estimates and the actual-mean
direction need to be stated explicitly; the cited UNIFORM sentence alone
does not say so.

This is the earliest remaining internal hypothesis gap I find after the
suffix-max correction. It is not a counterexample: the same scalar certificate
may well extend to c_m, but that extension is not proved by the text as
written. The required repair is either:

1. add the explicit last-cell endpoint derivation at v=c_m, including the
   D, G_ij, V, covariance, and actual-mean bounds; or
2. narrow the raw/envelope agreement claim to [s,U_m]=[s,c_{m−1}] and review
   any downstream statement that genuinely uses the final cell.

The high cutoffs themselves are U_i≤U_m, so the narrower statement appears
sufficient for the canonical high-score identification. I did not audit
ORDER_SPLIT or other downstream uses, as requested. The repaired-block
contradiction in FULL_ORDER §3 is unaffected because r≤m−1 and all its
debit arguments are at most c_r≤U_m.

## 5. Exact small checks

Run from eight-lab:

    python3 -B audit_activation_order_eight.py

The script uses only Fraction arithmetic and reports ALL EXACT CHECKS PASS.
It checks 498 abstract profit profiles with m=2,…,6, values in {1,2,3,4},
Y_1 maximal, and the final tie. For each it verifies the split/drop
equivalence, constancy from j*, the singleton-prefix identity, weak completed
order, the above-y index bound, and r<m. These are combinatorial checks only;
the abstract profiles are not claimed to be feasible or attaining sellers.

It also checks two feasible strict-cost rational sellers:

* Y=(4/5,3/5,3/5,2/5,3/5,3/5) has blocks (1,1),(2,2),(3,3),(4,5),(6,6),
  j*=2, p=4, and y=3/5. Thus p>j* but Y_{j*}=y, the pre-block singleton
  ranks tie, and only rank 1 is above y in the completion. It also has
  U_m=c_5=c_r=731/875.
* Y=(5/6,2/3,1/3,1/2,1/6,1/6) has later actual holes and gives the strict
  mean chain

      M_C=403829/677600 < M_R=415799/677600
      < M_O=419759/677600.

These examples test the algebra and domain logic, not the attaining-seller
stationarity hypotheses and not the large numerical certificates.

## Sources

* [eight-lab README](README.md), “Full activation and the last strict split”
* [ACTIVE_EIGHT.md](ACTIVE_EIGHT.md), especially §4
* [ATTAINMENT.md](ATTAINMENT.md)
* [TAIL_MOTION.md](../wave3/teamB_localization/TAIL_MOTION.md)
* [SPLIT_JOINT.md](../wave3/teamB_localization/SPLIT_JOINT.md)
* [TERMINAL_GLOBAL.md](../wave3/teamB_localization/TERMINAL_GLOBAL.md)
* [TOP_CONTACT.md](../wave3/teamB_localization/TOP_CONTACT.md), especially §5
* [FULL_ORDER.md](../wave3/teamB_localization/FULL_ORDER.md) and [FULL_ORDER_REVIEW.md](../wave3/teamB_localization/FULL_ORDER_REVIEW.md)
* [UNIFORM.md](../wave3/teamB_localization/UNIFORM.md) and [ENDPOINT.md](../wave3/teamB_localization/ENDPOINT.md)
* [ACTIVE_REDUCTION.md](../wave3/teamB_localization/ACTIVE_REDUCTION.md)
* [audit_activation_order_eight.py](audit_activation_order_eight.py)
