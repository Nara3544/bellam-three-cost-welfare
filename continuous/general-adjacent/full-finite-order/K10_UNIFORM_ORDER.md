# Strict optimal staircase order at every support count k≥8

**Theorem.** For every \(k\ge8\), every minimizing true equal-profit staircase with zero and \(k-1\) positive seller costs has strictly increasing positive-rank hazards, and strictly increasing positive-rank masses. The \(k=8\) and \(k=9\) cases are the separately checked [eight-cost candidate order at the valid sharp witness cap](https://github.com/Nara3544/bellam-three-cost-welfare/blob/507cd49de5f83799c6820cd4030d722826f07007/unified-k/eight-lab/sharp-candidate-domain/SHARP_CANDIDATE_DOMAIN.md), used in the [global eight-cost diagonal proof](https://github.com/Nara3544/bellam-three-cost-welfare/blob/d6a0b202867dfce4df65f2a767d1b69958ab4562/unified-k/eight-lab/sharp-diagonal/SHARP_DIAGONAL.md), and [nine-cost candidate order](https://github.com/Nara3544/bellam-three-cost-welfare/blob/effdbccd7b8d0dafa39746ad0fa9db693990e5d7/unified-k/nine-lab/ordered-candidate/README.md). The new arguments below handle all \(k\ge10\) in one support-independent certificate. There is no conclusion here that all unrestricted worst sellers are staircases at every such support size, that the optimum is unique, or that the exact value at an individual new finite size is known. Exact \(k=8\) and the old non-effective eventual unrestricted theorem are separate.

## 1. The cap holds throughout the full family at k≥10

Let \(K_c=4433/1000\). At the pinned rational ten-cost staircase the verified **actual** odds upper is \(44328143648360945/10^{16}<K_c\). In the independent true-primal recheck the canonical score was exactly one, and the ratio at every one of 518 reserve probes (259 cuts and their intervening midpoints/tail) was bounded by the recorded upper; the minimum loss occurred at reserve zero. See the [exact witness and its replay](https://github.com/Nara3544/bellam-three-cost-welfare/blob/2eb60a66b872752597c88eed0e6121cc153bbf7a/unified-k/breaker/verify_witnesses_k8_9_10.py). By [FAMILY-INTERIOR](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/continuous/rate/FAMILY-INTERIOR.md), all true family minima are interior, have strict activation \(d<Kr\) at their own odds \(K\), and strictly decrease as support grows. Thus for \(k\ge10\) every minimizing diagonal has **strictly** \(K<K_c\), without needing the earlier large-mesh witness.

The notation is \(a_j\) hazard, \(A=\sum a_j\), \(r=(1-x)/x\), \(q=\prod(1-a_j)\), \(C=(1+r)/q\), \(d=C-1-r-A\), and own odds \(K=(C+dH)/G\), with positive tree weights \(G,H\). From strict activation and strict sub-cap actual ratio,
\[
 d<K_c r,\qquad C+dH<K_c G.
\]
The exact finite and flow scalar tests are the same analytic masks as [UNIFORM_CAP_DOMAIN §1](https://github.com/Nara3544/bellam-three-cost-welfare/blob/3f97c645a1c61f7659348f592d623806ba9c412f/continuous/general-adjacent/effective-order/UNIFORM_CAP_DOMAIN.md), with the new cap and no nine-cost dimension or moments inserted. A \(1/512\) sum slab then nested \(1/512\) radius slab cover every strict candidate. The 418 retained first-stage sum slabs enclose \([79/256,9/8]\), and 26,956 retained flow cells give
\[
 A\in[85/256,247/256],\quad 3/200\le r\le41/128,\qquad \max_j a_j<31/100.
\]
The activation and positive \(C\) terms supply the original loose radius upper, which is safely below 12. When the lower root of the first radial interval occurs at zero, the trapezoid value \(p^2/(r+p)\) at \(p=0\) is explicitly set to zero, its continuous extension. All strict physical radii are positive.

The same conditional flow masks further certify, for **every** single hazard \(u\),
\[
 \mathcal M(A,r,u):=(1-u)^2(r+A)-(A-u)(r+A-u)>3/1000 .
 \tag{1}
\]
For four covering closed hazard bins \(u\in[0,1/5],[1/5,1/4],[1/4,3/10],[3/10,8/25]\) use the pointwise premise that **a** hazard is at least the bin's lower endpoint. This sharpens reciprocal survival, second moment and broad gain by the existing analytic bounds, resulting in 26,956 / 13,888 / 6,802 / 189 candidate cells respectively. At fixed \(u\), the polynomial is concave in \(A\) (coefficient \(-1\)) and affine in \(r\), so the minimum over each respective cell occurs at some \(A,r\) corner. At each of the four corners it is quadratic in \(u\); minimize exactly on the closed hazard strip at the endpoints and convex vertex if applicable. No optimization over a sampled physical witness is needed.

## 2. Broad count-free cubic signs: couple the root/deeper induction

Let \(0\le a_j\le8/25\) be any lower prefix, \(L=\sum a_j\), \(0\le s\le336/625\), \(L+s\le63/64\), \(1/75\le r\le21/64\), \(d(\mathbf a,s)\le K_c r\), and \(0\le D\le r\). Then the raw coefficient \(n_i(s)\) has \(n_i'''(s)\ge0\), strictly if \(D+L>0\). As before, the auxiliary mean is monotone when parent hazards are shortened or removed, so descending to a child preserves these hypotheses.

Use the pole expansion, signs and root bounds of [ALL_PREFIX_CURVATURE](https://github.com/Nara3544/bellam-three-cost-welfare/blob/b3979c68d7d5f51fc5b1717291ad22b1b65d40a1/continuous/general-adjacent/all-prefix-curvature/ALL_PREFIX_CURVATURE.md). Here the induction radius has enlarged. The no-common-root pole argument still applies: \(e=r+L\le21/16\), hence \(h(1+e)\le(8/25)(37/16)=37/50<1\); any positive slope parameter is \(<1\). Starting from the negative root slopes, the map \(\ell\mapsto-h\ell/(1-h\ell)\) again preserves positivity of residues and gives nonroot slopes in \([-8/17,1)\); the altered negative endpoint is used in the code. The normalized root residue bound is now
\[
 R_i\ \ge (4/25) M_i,\qquad M_i=D+(r+L)L ,
\]
by the prior proof's two scalar polynomials with the new domain, cap and target. At each child, use the sharper **rank-specific** root upper instead of a common bound:
\[
 R_{j-1}\le D+(r+p)p(1+p/2),\qquad p=\sum_{\ell<j}a_\ell.
\]
This is the exact same analytic estimate \(b_\ell^+\le(r+p)a_\ell\), followed by \(\sum a_\ell p_{\ell-1}\le p^2/2\), but do **not** replace \(p\) by the parent sum. The two-dimensional root checker has 52 masks and 158 confirmed leaves on 209 splits, depth 17.

For child hazard \(a\) and remaining suffix \(t=L-p-a\), denote the scalar transfer upper bounds from ALL_PREFIX_CURVATURE §3 by \(U_0\) for its root and \(U_1\) for each of its nonroot poles, **including** the factor \(L/a\). Their formula is unchanged except that the negative pole endpoint is \(-8/17\), and the \(\lambda<3/4\) auxiliary sign still holds. Seek the uniform normalized absolute nonroot sum \(E_i\le bM_i,\ b=3/20\). By the rank-specific upper and the child inductive hypothesis, the total absolute contribution from this child is at most
\[
 \frac aL\left[
 U_0\{D+(r+p)p(1+p/2)\}+bU_1\{D+(r+p)p\}\right].
\]
The normalized expression in brackets divided by \(D+(r+L)L\) is a linear fractional function of \(D\), so its maximum on \(0\le D\le r\) is attained at an endpoint (no derivative sign assumed). The scalar interval checker proves this quotient \(<b\) at both endpoints on all valid cells. For boxes touching \(L=0\) it avoids zero division in the \(D=0\) test by \((r+p)p\le (r+L)L\), testing \(U_0(1+p/2)+bU_1<b\) instead. At an actual \(L=0\) all nonroot contributions already vanish. As \(\sum a/L=1\), this closes the nonroot bound \(bM_i\) and
\[
 n_i'''(s)\ge \frac{6}{(r+L+s)^4}\left(\frac4{25}-\frac3{20}\right)M_i .
\]
The five-dimensional exact transfer checker reports 530,157 excluded and 861,049 positive leaves on 1,391,205 splits, depth 46. The small-\(a\) continuity convention and the exact reciprocal-survival scalar mask are as in the earlier proof. This argument couples the two debits before maximizing, rather than multiplying two global worst constants; no dependence on prefix length is introduced.

## 3. Descend from the top pair

At a minimizing diagonal in §1, the top pair is strictly increasing by [LAST_PAIR_ORDER](https://github.com/Nara3544/bellam-three-cost-welfare/blob/66a8ed4f459d4b25600439394b096fbd1fba0624/unified-k/eight-lab/tail-pairs/LAST_PAIR_ORDER.md), which uses the finite-count-independent UNIFORM endpoint slopes and applies at the present cap \(K<91/20\). Now descend. If a subsequent pair \(u\ge v\) is tied or inverted, the first hazard of the already ordered suffix exceeds \(v\). Thus the auxiliary prefix from the published GENERAL_ADJACENT argument exists: merge \(u,v\) into \(B=u+(1-u)v\), whose \(d\) is smaller than the original \(d\) by the extra higher hazard's contribution. For all \(s\in[0,B]\), \(d(\mathbf a,s)<K_c r\), \(L+s\le A<63/64\), and \(B<336/625=2(8/25)-(8/25)^2\). All other scalar conditions of §2 are strictly within its wider bounds. The positive slope and cubic signs therefore apply on the full needed interval; \(K<91/20\) and \(D=d/K<r\) throughout.

The tightened [physical-input adjacent inequality](PHYSICAL_ADJACENT_ORDER.md) requires \(A\le1\) and precisely the sufficient margin (1). Killing an inversion lowers the exact comparison residual by a positive amount at fixed old \(K\), so lowers the **actual** odds because the normalized tree gain remains positive. A tie is likewise excluded by the strict divided-limit derivative: perturb the two hazards in opposite directions at fixed \(r\), keeping other hazards fixed. The strict activation and the strictly higher suffix hazard persist. The scalar, polynomial and auxiliary domains all remain applicable in a sufficiently small neighborhood; one may use the strict cubic chamber slack and polynomial continuity for the frozen comparison even off stationarity. Thus the variation lowers the actual odds in one direction. Descending induction proves the claim for all \(k\ge10\). Increasing hazards imply increasing positive masses \(q a_j/P_j\) since \(P_j=\prod_{\ell\le j}(1-a_\ell)\) decreases. The mass at zero is not ordered.

### Replay
Compile the two C++17 files with signed `__int128`, and run them and `python3 -I verify_k10_uniform_shape.py`. All tests are exact directed dyadic or rational, with hard checks of expected counts. No finite tree with large support is expanded; the only finite witness replay is the pinned ten-cost rank. No direct proof of unrestricted finite-seller equal-revenue reduction at \(k\ge9\) is used or claimed.
