# Sharp numerical enclosure in the five-cost equal-profit witness family

**Scope.** This is a lower bound on the best-reserve welfare ratio of every instance in the five-parameter witness construction in [five-cost/README.md](https://github.com/Nara3544/bellam-three-cost-welfare/blob/main/five-cost/README.md). The infimum **within that family** is in [0.83065234636779748595, 0.83065234636779748596). The previously verified rational witness supplies the strict right inequality. The left inequality does not exclude more adverse instances outside this family, so it is **not a lower bound for unrestricted five-cost instances**. No reduction to this family is assumed.

## 1. Seller and buyer recursion

Use independent parameters a_0,...,a_3,x in (0,1), and set P_j = product_(0 <= i < j)(1-a_i), q=P_4. To avoid confusion between seller cost 0 and indices j, name the four positive seller costs C_i=1-P_(i+1)x. The seller has mass q at cost 0 and mass f_i=q a_i/P_(i+1) at C_i. The cumulative probability at C_i is q/P_(i+1). Let E(v)=E[(v-S)^+] and M=E[S]. On the interval with endpoints 1-P_j x and 1-P_(j+1)x, a buyer v has canonical coordinates j,z via

    v = 1-P_j x(1-z),       0 <= z <= a_j,     0 <= j <= 3.

Set j=4,z=1 for the root v=1. For a nonroot node with these coordinates, its scaled first-best gain is

    e_j(z) = E(v)/q = 1+x(sum_(i<j) a_i - 1 + z).

At the first lower endpoint 1-x, the scaled gain equals 1-x. Traversing the interval for index i adds x a_i to the scaled gain, because it has length P_i a_i x and seller CDF q/P_i. Its partial length in index j adds xz. The gap from C_3 to the root is 1-C_3=P_4x and adds x in the scaled gain; hence E(1)=q(1+x sum_i a_i) and M=1-E(1).

For every i<j with C_i<v, set

    s = product_(i<u<j)(1-a_u) * (1-z),
    g = f_i(v-C_i)/q = a_i x(1-s).

The adverse-tie threshold T_i(v)=C_i-a_i(v-C_i)/(1-a_i) is expressed as 1-P_ix(1-a_i s), hence the child coordinates are i,a_i s. All nonroot thresholds are positive and strictly below v: their interval starts at 1-P_i x >= 1-x>0, and g>0 means v>C_i>T_i(v). Give the child weight equal to parent weight times g/e_i(a_i s), since this is f_i(v-C_i)/E(T_i(v)). The root weight is 1. For a parent at its lower interval endpoint the edge with g identically zero is omitted; positive-gain edges are precisely those included. This yields eight nonroot entries counted with multiplicity. Equal values may be kept separate since welfare adds linearly.

## 2. The formula is the family's best-reserve welfare ratio

Assume adverse welfare tie-breaking and any reserve r>=0. For v<=1 and each positive seller cost,

    (v-C_i)Pr[S<=C_i] = qx - (1-v)q/P_(i+1)

decreases weakly with i. So, among admissible positive seller-cost bids, the earliest is best, and in a tie the earliest is least favorable for welfare whenever buyer profit is positive. If r<v, the bid r itself earns positive profit because the seller has mass at 0. Within any seller-cost interval, no higher bid below the next cost can improve on r. Thus if r lies in the interval below C_i starting at the preceding seller cost (0 for i=0), only r and C_i need comparison; the gain from C_i is missed precisely if r<=T_i(v), with equality adverse. If r is below that preceding cost, the buyer cannot need to jump past it to C_i: either the earlier feasible seller cost is at least as profitable, or a still earlier reserve bid wins. If r>=C_i but r<v, the buyer's reserve or cheapest feasible seller-cost bid already includes cost C_i. Combining these facts for each C_i<v, the realized loss from the buyer value v with weight W is exactly

    W * [ E(v) * 1_(r>=v) +
          sum_(i:C_i<v) f_i(v-C_i) * 1_(r<=T_i(v)) ].

For r=v or larger the opt-out action loses all gains and is the adverse choice. The zero cost is captured whenever r<v; seller costs equal to v contribute zero. Each edge of the tree thus contributes the same amount W_child E(v_child) either as the parent's missed gain if r<=v_child, or as the child's shutdown loss if r>=v_child. At equality it contributes twice; the root shutdown is additional. At r=0 every threshold exceeds 0, all edge losses count once, and the root is active. Therefore reserve 0 achieves the least aggregate loss, L=sum_nonroot W_j E(v_j), even including reserve endpoints.

In unnormalized weights the retained welfare at r=0 is B=1+M sum_nonroot W_j: first-best welfare from the unit root is 1, from each other node is W_j(M+E(v_j)), and the latter gains are removed in aggregate by L. Scaling weights does not change the ratio. Hence the family's optimal ratio is B/(B+L) for every parameter vector in the open cube, not merely at the displayed witness.

## 3. One polynomial covers the whole domain

For each path p ending at node j, let A_p be the product of its edge g polynomials, and let S_p contain the corresponding nonroot denominator entries. Use one denominator factor e_i for each of the eight tree entries, including any repetitions. Then W_j=A_p/product_(i in S_p)e_i. For target T=num/den, define

    K = product_all_entries e_i,
    D = (den-num)K
        + sum_p A_p product_(i not in S_p)e_i
                  * [ (den-num)M - num q e_j ].

Exactly, D/K=(den-num)B-num L. Every e_i>=1-x>0 on the open cube because the node's z is nonnegative; B+L is strictly positive (the root contributes 1). Consequently D>=0 implies the desired lower bound. The checker verifies D>=0 on the **closed cube** [0,1]^5 as a polynomial identity, without needing nonzero denominators at boundary points. The inequality therefore holds for every admissible parameter vector and for limits of their welfare ratios. It does not make a claim about degenerate buyer trees at such boundaries directly.

The single polynomial has 7172 nonzero power coefficients and multidegree (10,9,7,3,9). Integer Bernstein conversion uses x^j = sum_(k>=j) (choose(k,j)/choose(n,j)) B_(k,n)(x) in each axis. The code obtains the numerator for each coefficient by contraction with choose(n-j,k-j), then multiplies each entry by the least common multiple of choose(n,k) divided by choose(n,k). Overall positive scalars can be dropped for sign checking.

Each pending box's coefficients are represented by exact integer data or downward-rounded integer lower bounds after common positive scaling. De Casteljau subdivision at 1/2 uses floor of the pairwise mean: applied to lower bounds, it gives lower bounds on child coefficients because the exact averages are monotone in their inputs. Packed entries have magnitude at most 2^61, so the additions fit signed int64. When rounding could be relevant the program can replay the dyadic path from the exact root coefficients. In exact replay, each child receives a common factor 2^n for axis degree n to avoid fractions. An exact replay can certify directly, or reset the rounded lower bounds with a fresh positive scaling. Which box to bisect and whether to repack affect only the running time. A leaf is accepted only when all its exact coefficients, or their rounded lower bounds, are nonnegative. The binary tree covers the full closed cube since neither child is omitted. Tensor Bernstein polynomials are nonnegative there; each leaf sign certificate therefore holds throughout that leaf.

## 4. Replay

Run the accompanying verify_diagonal.py as verify_diagonal.py under Python 3.10+ with NumPy (local replay used Python 3.12.16 and NumPy 2.3.5). It requires no optimizer, cached coefficients, network data or random seeds. Its default target is 0.83065234636779748595. Expected output:

    Target: 0.83065234636779748595
    Denominator factors: 8 polynomial terms: 7172
    Bernstein shape: (11, 10, 8, 4, 10)
    Certified leaves: 1532 bisected: 1531 maximum total depth: 166 exact repacks: 8
    PASS: lower bound for the equal-profit five-cost family.

For the strict upper bound run the preexisting five-cost/witness.py; that verifier enumerates reserve responses with exact rational arithmetic, using a formulation separate from this polynomial.
