# Independent audit: local eight-cost welfare and fixed-seller certificates

## Verdict

The corrected local profile proof and checker pass. The guarantee is at least $K/(1+K)=0.819612$ for every buyer distribution with finite mean against every seller in the stated independent coordinate box. The box is centered at the explicitly rounded equal-profit seller: hazards $(476,598,692,761,813,858,898)/10^4$, diagonal profit parameter $9167/10000$, $\bar c_i=1-xP_i$, $\bar F_i=P_7/P_i$, and exact radius $1/54000000$ in each of the seven positive costs and seven nonterminal cumulative probabilities. The bottom cost stays $0$; the terminal cumulative mass stays $1$. Neither arbitrary sellers nor the global eight-cost optimum are covered.

## Mathematical audit

1. **Low values.** The positive-bid profit lines are strictly ordered below the largest allowed type in the ordered region. The adjacent missed-rank cutoff equals $t_i(v)=v-(v-c_i)F_i/F_{i-1}$ and lies in its true lower reserve cell whenever a rank has positive first-best gain. For the normalized low raw score, multiplying its derivative by $E^2$ gives a positive baseline $F_jM$, a nonnegative covariance of ordered coefficients and child scores, and a negative derivative contribution. The prior-stage bound $0\le n'\le KF/E$ majorizes that negative part by the quantity explicitly certified in the note. The test's lower margin exceeds $83/1000$. Zero gain at cost boundaries and the continuity of preceding scores make the finite raw recursion the true running maximum.
2. **Ties and high types.** Candidate lower acceptance cells are discarded only by a strict profit inequality; the higher slope makes that defeat persist above the bin's left endpoint. On each survivor the cutoff is bounded at the actual high type first, using the largest surviving acceptance probability, and then at the bin's lower endpoint by decreasing affinity. This order matters in the first bin, where its left endpoint may be below the actual largest cost. The winning price at a positive-profit tie is the lower price, whose welfare is weakly worse. The reserve distribution is atomless at each possible missed-rank cutoff.
3. **Physical clipping and interval arithmetic.** Upper tests evaluate at $\min(U,c_i)$, enclosed by $[\min(U,c_i^{lo}),\min(U,c_i^{hi})]$ even when $U$ exceeds an actual rank cost. The low test uses the full $c_7$ interval. This corrects the earlier draft's unproved evaluations at shared upper endpoints beyond the physical cell. Recursive gain positive parts, descending ranks, and interval denominator checks all give outward enclosures. Arithmetic is exact Fraction arithmetic, with no machine float in the certificate.
4. **Intermediate interval and tail.** On $[19/20,v_-]$, the stated guards keep actual high cutoff values in their adjacent rank cells, and recursively keep each child in the appropriate physical formula, including base-cell activation. The chain-rule interval calculation encloses the derivative on all physical inputs even when dependency widens an arithmetic interval past an endpoint. The explicit overlap at closed bin boundaries leaves no seam, and $8f_7>c_7$ makes the score identically zero above $8$.

## Reproduction

I executed both staged Python checkers with assertions enabled and no file writes or network. The local checker passed. A separate diagnostic replay of the corrected local algorithm produced these directed rational bounds:

| Quantity | Bound |
| --- | ---: |
| $n(c_7)$, upper | $4698290109658/10^{12}$ |
| Central strip score, upper | $999999980787/10^{12}$ |
| Maximum across the eight lower bins, upper | $983972715233/10^{12}$ |
| Wide upper bin score, upper | $695270266325/10^{12}$ |
| Ordered intermediate derivative, lower | $354049312088/10^{12}$ |

I also audited and ran the separate algebraic fixed-seller package. It checks 1,449 rational examples of the cutoff formula, including the exact adverse bid at the computed cutoff, and reproduces the fixed-seller bypass witness: the low score and the high score at $v=1$ pass, but the score at $v=6/5$ exceeds one. The maximum score is bounded by $1.01176477<\sup S_K<1.01176479$. A nonmonotone example and three fixed eight-cost bypass sellers pass the full low and high tests; each of the three uses 29 high subdivisions. This package relies on SymPy's exact root isolation; it is not independently kernel-formalized. Exact algebraic decidability is a mathematical result; the implemented rational-enclosure prototype may be inconclusive when an enclosure straddles the target.

The local certificate is self-contained and uses only the Python standard library. None of these results determines the global guarantee for eight costs. Nothing from a separate manuscript or from private communication is included here.
