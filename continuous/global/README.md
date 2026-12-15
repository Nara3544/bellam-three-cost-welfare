# The unrestricted true-welfare guarantee: proof map and replay

**Research status.** Computer-assisted proof independently replayed and analytically cross-checked. Not peer-reviewed or formally verified. The claim here is the exact variational characterization below, with its numerical enclosure and uniqueness independently certified in a separate proof.

**Sharp guarantee: approximately 80.1503735134186% of first-best expected welfare.** The rigorous [50-decimal bracket and uniqueness proof](FAMILY.md) enclose the attained Bellam-family minimum. Combined with the unrestricted reduction and [classification](CLASSIFICATION.md), this gives a single adverse-tie minimizing pair up to common positive scaling. The infimum is the same under other profit tie rules, though not attained under welfare-maximizing ties.

Run `python3 -IB verify_family.py` and `python3 -IB verify_family_independent.py` separately, with no inputs. These implement integer and independently written 100-digit outward Decimal checks. The latter's SHA-256 is `c625ff4fdb8d09d15fc4445301231e12844f1d70080991f3ba8931d0d7500005`. Both certify the same strict interval of width $10^{-50}$ and uniqueness. See [FAMILY.md](FAMILY.md) for the exact bounds and parameters.

Let seller cost $C$ and buyer value $V$ be independent nonnegative random variables of finite mean with $\mathbf E\max(C,V)>0$. The designer selects a deterministic reserve $R\ge0$. The buyer either opts out or bids $p\ge R$ to maximize $(V-p)F(p)$, where $F$ is the seller CDF. A seller accepts at equality. Use the least-acceptance optimal action, including opt-out when best profit is zero. Welfare is $V$ on trade and $C$ otherwise. Write $\Gamma$ for the infimum over all such pairs of the supremal reserve welfare divided by $\mathbf E\max(C,V)$.

**Theorem.** The unrestricted value is
$$
 \Gamma=\min_{h>1,\ 0<u<1}\rho_{\mathrm{Bellam}}(h,u)
$$
for the flat-loss family of [Bellam v2, §5, Steps 1–6](https://arxiv.org/html/2612.03036v2#S5). After scaling the highest seller cost to 1, its seller is $F(s)=(h-1)/(h-\max\{u,s\})$ on $[0,1]$. A worst buyer can be chosen with one unit at $h$ and density $w(s)F'(s)/E(s)$ on $(u,1)$, normalized at the end, where $E(s)=\int_0^s F$ and $w''=wF'/E,\ w(1)=h-1,\ w'(1)=-1$. This concerns actual optimal bids, not a relaxation that forces every buyer to post the reserve.

## Read in this order

1. **Existence and normalization.** [Attainment](../ATTAINMENT.md), [canonical reserves](../CANONICAL.md), [finite horizon](../HORIZON.md), then [one separated high buyer](../SUPPORT.md). Choose a compact minimizing pair with high value $H$ above all costs. The canonical reserve prefix padded at the highest cost has a positive pad and binds there. Put $\gamma=\Gamma$, $A=\gamma/(1-\gamma)$ and scale costs and values so $\mathbf EC=A$. The activation level is now 1 in the variable $z=E(R)$.
2. **What full posting would imply.** The [one-switch lemma](../POSTING.md) proves a conditional statement only: if $(H-s)F(s)$ is nonincreasing, its global extremality forces one flat CDF interval followed by equal revenue. It also supplies the posting reserve density used below. The next steps prove the missing premise, without assuming that seller atoms or price jumps are absent.
3. **Bound the range.** [Level bound](S54.md) uses the analytic comparison of the [one-parameter proof](../oneparam-790/PROOF.md) to give $1<S=H-A<54$. This uses Bellam's upper bound $\gamma\le0.8016$; it does not assume a lower guarantee of $0.790$.
4. **Compare true bids.** [Bridge](BRIDGE.md), §§1–4, and [level projection](LEVEL.md), §§1 and 4. Replace the seller by a posting seller preserving the high buyer's best profit at each surplus level. Compare realized gains, including the high buyer's actual jump over each gap. All gaps beginning at a contact have a strictly favorable integrated comparison. If there is no gap containing level 1, the original seller must already coincide with the projection.
5. **Exclude the gap containing activation.** [Bridge](BRIDGE.md), §§5–6, uses both the actual low bids available at activation and the price at the far end of this gap. The projected seller uses less mean; [projected dual bounds](PROJECTED.md) quantify the resulting slack for $20\le S\le54$. Below 20 the analytic estimate in §4 suffices. The [startup inequality](STARTUP.md) gives the strict reverse of the necessary inequality (12) on all nine closed bands, including the common endpoints.
6. **Conclude.** Step 5 leaves full posting; step 2 identifies a minimizing member of the family. Conversely every such family member is an admissible independent pair. This proves equality with an attained minimum. Uniqueness and the value bracket use the separate family optimization proof, rather than any assertion of optimality of rounded parameters.

No discretized search is treated as an existence proof. In the bridge the signed comparison measure has a possibly negative pad **only** at a reserve with known exact target equality. It is not used as a randomized mechanism. The certificate margins below are for intermediate inequalities, not percentage improvements in welfare.

## Consequences for all worst pairs and ties

[Every adverse-tie minimizing pair](CLASSIFICATION.md) is a scaled minimizing member of the same family; its seller law uniquely determines its minimizing buyer. [Measurable tie rules share the same infimum](TIES.md), but the infimum is not attained when ties always favor the outcome with greatest welfare. The [family proof](FAMILY.md) separately proves uniqueness of the minimizing parameters.

## Reproduce the three finite checks

Run from the directory containing this file. Use Python 3.10+ (standard library, no optimization flags) and a C++17 compiler supporting signed 128-bit integers. No network, solver or external data is needed.
Compressed certificate SHA-256: `S_data.json.gz` = `a7487f3fd1959fe8615c3a35afbc8c6d7aae5c14159d93d2befd95296d1ab012`; `projected.json.gz` = `c51d665c645d1579107eeedc996ccc39539ab0262bf1e6bc6d7a6c3ba4318a83`.

```sh
python3 -c "from pathlib import Path; from gzip import decompress; p=Path('S_data.json'); p.write_bytes(decompress(Path(str(p)+'.gz').read_bytes())); p=Path('projected.json'); p.write_bytes(decompress(Path(str(p)+'.gz').read_bytes()))"
python3 -I verify_S.py S_data.json
python3 -I verify_projected.py projected.json
g++ -std=c++17 -O3 startup_check.cpp -o startup_check
./startup_check
python3 -IB verify_S_independent.py S_data.json
python3 -IB verify_projected_independent.py projected.json
python3 -IB startup_independent.py
```

All commands must return zero. Expected checks:

| Check | Coverage | Expected result |
|---|---|---|
| Large $S$ | 17 intervals, 4,360 cells | minimum scaled margin 62,114,217,099 in units of $10^{-12}$ |
| Projected dual | 150 intervals, 19,928 cells | minimum scaled margin 5,183,625,792 in units of $10^{-12}$ |
| Startup | 9 bands, 142,221 boxes, 1,187,990 integration cells visited | all nine bands pass |

The three linked certificate notes give file hashes and derivations. The [startup note](STARTUP.md) also gives a signed-overflow sanitizer replay. Reviewing the deterministic checks is necessary but does not replace checking the analytic reductions, in particular the strict-prefix convention, contact endpoints, possible activation atom and signs in (2), (7), (9) and (12) of the bridge.

The independent replay sources use outward Decimal arithmetic for the two data certificates and arbitrary-precision integers for startup. A separate [restricted-class proof](RESTRICTED.md) gives the same Bellam-family reduction for the full-posting subclass without the global bridge.
