# Independent audit of BLOCK_TRANSFER.md and verify_block.py

Target: [BLOCK_TRANSFER.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/BLOCK_TRANSFER.md)  
Target SHA-256: `107821d5f18811249be4516c6b1767224f5bc06390426e8ce12bb7ed72db948a`  
Script: [verify_block.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_block.py)  
Script SHA-256: `dcbba781386d8a7e8f8ffb82d46df590a98b2ce06e0711abcec8eac159ca29ab`

Checked against LIVE_BLOCK, INACTIVE_MASS, INACTIVE_TRANSFER,
UNIFORM_REENTRY, TERMINAL_GLOBAL, EXPOSURE, and finite-support/THEOREM
(B)-(F), plus the existing LIVE_REVIEW, MASS_REVIEW, and TRANSFER_REVIEW.
No git commands were run. This file is the only repository write.

## Verdict

**No blocking mathematical error or unsound checker rejection found.**
The new transfer source, per-node estimate, flow cancellation, Cauchy
bound, and absolute-mass inequality all re-derive correctly. The exact
replay reproduces both documented counts. The interval directions are
sound, including the subtle moment and negative-bracket cases.

The result is conditionally sound on the stated LIVE_BLOCK /
INACTIVE_MASS / INACTIVE_TRANSFER / TERMINAL_GLOBAL framework. Three
non-blocking exposition issues are listed below. Prerequisite framework
obligations are not re-proved here.

## 1. Transfer from an arbitrary inactive rank

For q increased at unit speed at the expense of f_j, with b=c_j, the
frozen-equation derivatives in original mass units are

    E'(v)=min(v,b),   M'=-b,   g_j'(v)=-(v-b)_+.

Thus the nonroot source is equivalently

    b+(K-n_v)min(v,b)-(v-b)_+ n_child
      = min(v,b)(K+1-n_v)+(b-v)_+-(v-b)_+ n_child,

which is exactly the displayed source. The root source is proportional
to n(theta_j(1)) and vanishes because every j<=l is inactive.

The bid-profit feasibility argument is also correct. Below b the
acceptance mass increases by epsilon; at and above b it is unchanged.
The multiplier is therefore nonincreasing in price. Consequently the
smallest new winning price cannot exceed an old winning price, including
under the adverse least-acceptance tie rule. Every old miss remains a
miss, old cutoffs cannot move downward, and the fixed frozen tree remains
admissible. Discarded contributions remain nonnegative. No leaf-motion
term is needed for this fixed-tree derivative; any additional motion
would require a separate analysis.

Put A=K+1-n_v, so 0<=A<=L, and beta=h+(b-h)/L. The per-node estimate
re-derives as follows.

- If v<=b, the source before the child term is S=vA+b-v. It is linear
  in A. At A=0, S=b-v>=0. At A=L,
  S-beta*L=(L-1)(v-h)>=0. Hence S>=beta*A throughout 0<=A<=L.
- If v>=b, then beta<=b and the moving child's score is at most N=n(b),
  because its selected argument is at most theta_j(v)<=c_j=b. Therefore
  S>=bA-(v-b)N>=beta*A-N(v-b)_+.

Summing with weights and using the radial identity

    Sum w(K+1-n_v)=(1+H)/q=C(1+H)/Q

gives precisely inequality (1). The right-derivative sign is the correct
one for this one-sided perturbation.

## 2. Simultaneous transfers

The positive-linear-combination claim is valid, although the writeup does
not show the feasibility calculation. For rates lambda_j, the acceptance
increase at price p is

    Sum_j lambda_j - Sum_{j:c_j<=p} lambda_j
      = Sum_{j:c_j>p} lambda_j.

The simultaneous multiplier is therefore

    1 + [Sum_{j:c_j>p} lambda_j]/F(p).

Its numerator is nonnegative and nonincreasing, while F(p) is
nondecreasing, so the multiplier is nonincreasing. The same miss
preservation applies, and the local sources and root terms are linear in
the rates. This supplies the missing derivation; it is not a counterexample
to the claim.

## 3. Separate j=l bound

For every selected nonroot v>b=c_l, all inactive prefix gains are active,
so

    L_v=v-mu+Sum_{i>l} g_vi(v).

An incoming edge to such a node must be live: a prefix edge has child
value at most c_i<=c_l=b. Its parent is the root or another selected node
above b. Write S for the selected nonroots above b, and Out_S for all
outgoing live gains from S, including discarded edges. Incoming-flow
cancellation and subtraction of Out_S give

    Sum_{v in S} w(v-mu) = Sum_{v in S} wL_v-Out_S
      <= root live gains to S <= z.

The inequality retains only root-to-S gains and drops gains from S to
nodes outside S. Discarded outgoing gains only help the inequality. Finally mu<=b and
b<v<=1 imply

    (v-b)/(v-mu) <= (1-b)/(1-mu),

because the left ratio is nondecreasing in v. This proves the separate
bound exactly as stated.

## 4. Absolute-mass consequence

For j=1, first-level nodes at or below b have total score at most Nz,
since their scores are z_i n(v_i), n(v_i)<=N, and their z_i sum to at
most z. Hence the first-level score above b is at least (C-Nz)_+.

For that above-b first-level set, Cauchy gives

    (Sum s_i)^2 <= (Sum s_i/L_i)(Sum s_i L_i)
      <= (L W)(C D*),

using s_i/L_i=w_i n_i<=L w_i, the fact that all above-b nonroot weights
are included in W, and Sum s_i L_i<=C D* from INACTIVE_MASS. Thus

    W >= (C-Nz)_+^2/(L C D*).

The edge-cancellation identity also checks. Since every selected nonroot
value exceeds h and H-W is the weight at or below b,

    Sum_{v>b} wv <= z/Q-h(H-W).

Subtracting bW yields

    Sum w(v-b)_+ <= z/Q-hH-(b-h)W.

Combining this with (1), multiplied by Q, proves the displayed absolute
mass inequality.

## 5. Initial checker domain

The closed initial box covers the strict parameter range without any
internal-hole assumption:

- INACTIVE_MASS gives Q>9/20, while q<=F gives Q<=1.
- q>1/3 and C/Q=1/q give C<3Q<=3. The degree-five Taylor lower bound at
  11/10 is 3.0012584167...>3, so t<11/10.
- C<=Lz<=Lt(1-c)<=Lt. If t<=9/40<1, monotonicity of exp(t)/t on (0,1)
  and the cubic lower bound at 9/40 give exp(t)/t>L (the cubic value is
  1.2522109375, whereas L*(9/40)=1.24875), a contradiction. Thus t>9/40.
- Using exp(t)>=e*t and e>5/2 in C<=Lt(1-c) gives
  1-c>50/111, hence c<61/111<3/5.

The rational exponential bounds in verify_inactive_mass.py are also
correct: the degree-12 sum is a lower bound for nonnegative x, and the
geometric tail bound is valid throughout this box (x<=11/10<13).

## 6. Interval directions and rejection logic

The following directions were checked analytically:

- C uses the lower exponential endpoint; the first test uses the upper
  endpoint at T. Since original q=Q/C, a box with
  Q_lo>(69/200)C_hi already satisfies the desired conclusion and cannot
  contain a counterexample with q<=69/200.
- z_hi=T(1-c_lo), mu_lo=(1-Q_hi)c_lo, and the displayed h_lo follow from
  z<=t(1-c), mu>=(1-Q)c, and monotonicity of
  exp(t)-1-t(1-c)+(1-Q)c. Using K=91/20 in the denominator is conservative.
- C_lo>=3Q_hi contradicts C/Q=1/q<3; C_lo>Lz_hi contradicts C<=Lz;
  h_lo>=c_hi contradicts h<c; and D_hi<=0 contradicts D*>0.
- D_hi uses lower mu and C and upper z and t in the subtracted C/(Lt)
  term. H_lo is a lower bound for INACTIVE_MASS (2): the expression is
  increasing in C/Q and decreasing in D*, and surviving boxes have
  L-C_lo/Q_hi>L-3>0.
- beta_lo is conservative. If c_lo>=h_lo this is direct monotonicity;
  otherwise beta_lo=h_lo<=h<=beta because h<c.
- N_hi=K_hi(1-h_lo/c_hi) is an upper bound for N=K(1-h/c), and is
  strictly positive after the h_lo<c_hi test.
- W_lo uses upper N,z,D* and lower C in the factored Cauchy bound. The
  positive part is taken before squaring, so its direction is sound.

The moment substitution is the subtlest step. With h0=h_lo, c0=c_lo,
H0=H_lo, W0=W_lo, actual H>=W and h<c give

    hH+(c-h)W >= h0 H+(c-h0)W.

Here h0>=0 and c>h0. Lowering H and W independently, and c to c0 when
c0>h0, gives exactly

    h0 H0+max(0,c0-h0)W0.

Thus the code's moment is a valid lower bound even when H0<W0.

For the final comparison, write B=z-QM. The code forms
B_box=z_hi-Q_lo M_lo, so actual B<=B_box. If B_box>=0, then actual
N*B<=N_hi*B_box, including the case actual B<0. If B_box<0, the product
N_hi*B_box is not an interval upper bound; rejection is instead valid by
sign: actual B<0, actual N>0, and the actual left side is positive. The
code's strict comparison therefore rejects only genuine contradictions.
All arithmetic is rational, and every unresolved box below the width
threshold aborts.

## 7. Replay and independent checks

Running `python3 -B verify_block.py` produced exactly:

    PASS 22519
    PASS block 12797

The import of verify_inactive_mass intentionally executes the prerequisite
search first, explaining the two lines. Runtime was about 2.1 seconds.

An instrumented replay of the same 12,797 block nodes found 5,040 rejections
by the final transfer inequality; every one had strictly positive computed
W. No final rejection relied on a negative bracket. As a mutation check,
setting W=0 still passed, with 20,207 block nodes. Thus W strengthens the
bound and reduces the search, but is not necessary for this particular
q>69/200 exclusion.

A separate seeded randomized bracketing test checked C,z,mu,h,D,H,beta,N,W,
and the moment against interior admissible values. It passed 21,503
admissible samples with no reversed bound; draws outside the formula domain
were skipped. This numerical test is auxiliary to the analytic checks above.

## Precise exposition issues

1. **Nonroot convention should be explicit** at BLOCK_TRANSFER.md:33 and in
   the preceding weight sums. W must be the sum over selected nonroot weights
   at v>b. Including the root would make H>=W false and would invalidate the
   incoming-edge telescoping. The intended convention is clear from context,
   but it is load-bearing.
2. **Simultaneous feasibility is under-derived** at BLOCK_TRANSFER.md:21-22.
   The multiplier formula in Section 2 above should be included; linearity of
   the derivative alone would not prove feasibility of a simultaneous move.
3. **The negative-bracket sentence is compressed** at BLOCK_TRANSFER.md:51-53.
   When the bracket is negative, N_hi times that bracket is not an upper
   bound. The valid argument is the sign argument in Section 6, using actual
   N>0 and positive left side. After the h_lo<c_hi rejection, N_hi>0 as well,
   so "even if multiplied by zero" is not the relevant code case.

## Reservations

This audit re-derived the new arguments but did not re-prove seller
attainment, the frozen-certificate framework, or every prerequisite in
LIVE_BLOCK and INACTIVE_MASS. Existing LIVE_REVIEW objections therefore
remain transitive dependencies. BLOCK_TRANSFER assumes l>0, so LIVE_REVIEW's
l=0 radial-scope objection is outside this note's stated case. It uses only
INACTIVE_TRANSFER's radial identity, not the withdrawn stronger-test claims.
