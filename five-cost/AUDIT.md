# Five-cost witness: independent replay from directional best responses

**PASS, upper witness only.** I independently checked the nine-buyer witness with the five input numerators $(87341320220,112671202115,129072804143,141769916827,901996502713)$ over $10^{12}$. Its maximum welfare ratio $r$ satisfies
$$
 \lfloor10^{30}r\rfloor=830652346367797485951117955698.
$$
In particular $\gamma_5\le r<0.83065234636779748596$, with an exact strict margin greater than $888204\cdot10^{-26}$ below the displayed upper endpoint. This is **not** a lower bound for $\gamma_5$, or an assertion that the trial family is optimal.

## Independent construction

The companion checker below takes the five rational trial parameters as inputs. It uses neither the advertised formulas for the buyer thresholds and child masses nor the aggregate payoff identity. It builds the buyer law from the jumps of actual best responses, then directly checks the continuum of designer reserves for that law. Running the two scripts and comparing their outputs gave identical unnormalized buyer measures, seller costs and probabilities, first-best totals, and payoffs at every endpoint, open cell and tail, as rational numbers.

For a given buyer, within each seller-cost interval the best feasible price is among the reserve itself and seller costs no lower than that reserve, or the buyer opts out. These exhaust positive-profit choices because the lowest feasible price over a fixed acceptance set maximizes profit. Only the reserve payoff varies with the reserve; all admissible seller-node payoffs are constant. Its crossings with those constants and zero, and the feasibility changes at seller costs, exhaust the cell boundaries. Above the highest seller cost only a shutdown can intervene. Ties between two constant bids on an entire interval do not generate additional boundaries.

For $R=t+\sigma\epsilon$ with $\sigma\in\{-1,0,1\}$ and a formal positive infinitesimal $\epsilon$, each profit is exactly affine in $\epsilon$. Order actions lexicographically by the constant and infinitesimal coefficients of profit, then by the negative number of accepted seller atoms. The latter is equivalent to least acceptance because all masses are strictly positive. Opt-out wins zero-profit ties. Compute welfare directly from the accepted ranks, including the retained seller costs on the nontrading ranks. This treats exact endpoints and one-sided limits separately.

Start with a unit buyer atom at 1. For a buyer of weight $w$ at value $v$, take the direct right-minus-left jump in welfare at every interior crossing $0<t<v$. Whenever that jump is strictly positive, add a buyer weight at $t$ equal to $w$ times that jump divided by the left-minus-right welfare drop of type $t$ at her own shutdown. Processing in descending order ensures that all incoming weights are known before handling a new type. Even if this search heuristic were to miss a jump, the independently repeated exact continuum comparison for the resulting nine-atom law is sufficient for certification.

The event set consists of 11 points, including 0 and 1. The ten open intervals between them all attain the maximum. Among the endpoints only zero and the highest seller cost do. At each of the eight nonroot buyer values there is a strict welfare debit exactly equal to that buyer's normalized mass times her first-best gains. At and above 1 every buyer opts out. Thus none of the endpoint conventions increases the reported maximum.

**Minor clarifications for the original note, optional.** Call $1+M\sum_{v<1}w_v$ the *maximal unnormalized* achieved welfare, not the expectation after probability normalization. Its identity follows because $E(1)=1-M$ at the root and $\sum_{v<1}w_v E(v)$ cancels from the first-best total. In the original checker taking minimum welfare among profit ties equals least acceptance: for positive maximum profit every newly accepted cost is strictly below the buyer value, and at zero maximum profit opting out minimizes welfare weakly. The directional checker below instead implements least acceptance literally.

## Reproduction

The following standalone script uses only Python's standard library, all comparisons are rational, and all checks remain enabled with optimization.



[Run the independent checker](verify_independent.py).
