# Nonlinear prefix leakage for an inactive extremizing seller

**Scope.** A necessary condition for an adverse attaining seller with at least one inactive positive high rank. This is an analytic tree inequality; it does not by itself exclude any new support count or assert a uniformly effective staircase threshold. Its intended use is to strengthen the existing exact interval startup or few-live tests without changing other hypotheses.

## Notation and disjoint subtrees

Use the finite canonical high tree construction and unfolding in [TERMINAL_GLOBAL](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/wave3/teamB_localization/TERMINAL_GLOBAL.md) as applied to retained branches by [INACTIVE_TRANSFER](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/wave3/teamB_localization/INACTIVE_TRANSFER.md) and LIVE_BLOCK; TERMINAL_GLOBAL’s preceding full-activation hypothesis is not imported. Work at the **actual** attaining odds \(K\), with high value 1 and minimum seller cost zero. Let \(\ell\ge1\) be the last inactive rank; [LIVE_BLOCK](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/wave3/teamB_localization/LIVE_BLOCK.md) gives the initial-block property. Consistent with [THREE_LIVE](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/wave3/teamB_localization/THREE_LIVE.md) and [PREFIX_FLOW](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/wave3/teamB_localization/PREFIX_FLOW.md), use
\[
 F=F_\ell,\ Q=f_0/F,\ C=1/F,\quad
 L(v)=E(v)/F,\ d=M/F,\quad B_i=L(c_i),\ B=B_\ell,\quad p_i=F_i/F .
\]
Here \(H\) is all nonroot weight, \(W\) is the weight of nodes entered by a live-index edge, \(G=\sum_{\rm live\ incoming}w_vL(v)\), and \(H_p=H-W\). Each prefix-index edge takes its child below its own cost \(c_i\le c_\ell\), so thereafter every descendant is also prefix. Because inactive ranks contribute nothing at the high root, each prefix-only subtree begins with an edge out of a live node. Take only such **first transitions**, not internal prefix edges. Their source nodes and ranks may repeat, but the child occurrences and rooted subtrees are disjoint.

For transition \(e\) of rank \(i\le\ell\), let the parent be at physical value \(v\), with weight \(w_e>0\), and let \(g_e=f_i(v-c_i)/F>0\) be its normalized edge gain. A retained child's selected value \(u_e\le\theta_i(v)\) satisfies
\[
 u_e\le c_i-\frac{g_e}{p_{i-1}}.
\]
Indeed, at any reserve \(R\) allowing a missed-\(i\) positive action, the chosen bid is below \(c_i\), has probability at most \(F_{i-1}\), and earns at most \(F_{i-1}(v-R)\), while the feasible bid \(c_i\) earns \(F_i(v-c_i)>0\). Solve \((v-R)F_{i-1}\ge(v-c_i)F_i\), then take the supremum over reserves. This comparison includes ties and needs no interior contact, no activation assumption on the missing-\(i\) cutoff itself, and no monotonicity beyond the winning bid inequality.

Since \(L\) increases with slope at least \(Q\), every node \(u\) in this entire subtree has
\[
 L(u)\le L(u_e)\le B_i-Qg_e/p_{i-1}\le B-Qg_e/p_{i-1}.
\]
The child weight is \(w_e g_e/L(u_e)\), in particular the subtree mass \(H_e\ge w_e g_e/B_i\). All retained scores are positive. In fact a minimum selected nonroot value has no retained child and so its raw positive score is \(K-d/L(u)>0\). Monotonicity of \(L\) gives \(K L(u)-d>0\) at every retained node. This positivity helps interpret leakage but the exact telescope is valid without assuming distinct numerical child values.

## Signed mass debit and its discriminant

In each transition subtree, summing the frozen equations with their weights cancels **internal** gain-times-score contributions exactly:
\[
 w_e g_e n(u_e)=\sum_{u\ {\rm in\ subtree}\ e}w_u(KL(u)-d).
\]
This preserves the \(-d\) contribution from every node, unlike an upper bound that only divides a total transition score by \(B n(c_\ell)\). Let \(J_0=\sum_e w_e g_e n(u_e)\), \(z_0=\sum_e w_e g_e\), and let \(S=\sum_{i=1}^\ell p_{i-1}B_i>0\). Then
\[
 \begin{aligned}
 J_0 &\le (KB-d)H_p-KQ\sum_e\frac{w_e g_e^2}{p_{i-1}B_i},\\
 \sum_e\frac{w_e g_e^2}{p_{i-1}B_i}
   &\ge \frac{z_0^2}{\sum_e w_e p_{i-1}B_i}\ge \frac{z_0^2}{W S}.
 \end{aligned}
\]
Each live node has at most one child of each rank, so the last comparison does not count unlimited arbitrary multiplicities. If \(U=(C+dW-KG^+)_{+}\) with \(G^+\ge G\), the sum over the live-only frozen equations gives \(J_0=C+dW-KG\ge U\) when the latter is positive; since \(J_0\ge0\), the weak inequality holds in all cases. For any valid cap \(N\ge n(c_\ell)>0\), \(z_0\ge U/N\) by monotonicity. Thus with \(A=KB-d>0\),
\[
 \boxed{\ U+\frac{KQ(U/N)^2}{W S}\ \le\ A(H-W).\ }
\]
Here actual \(W>0\) by high equality. \(A>0\) since \(c_\ell\ge c_1>h=d/(KQ)\), \(B\ge Qc_\ell\). A simple direct necessary pair of scalar conditions is
\[
 AH\ge U,\qquad
 (AH-U)^2\ge 4 A KQ (U/N)^2/S .
\]
It follows by maximizing \(W(AH-U-AW)\) over the whole real line. If a separate closed interval for \(W\) exists, maximize over that interval, using the clamped vertex \((AH-U)/(2A)\) and the interval endpoints. This can dramatically reduce the admissible live/prefix weight split without recursing through all distributions. If \(U=0\), the dropped positive terms make the test weak; no sign inference from the artificial positivity of \(U/N\) is needed.

An earlier [CHARGED_WEIGHT](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/wave3/teamB_localization/CHARGED_WEIGHT.md) estimate uses all prefix edges (including internal ones) in one of its terms. The \(U\) above counts only first transitions. **Do not** substitute a lower bound for the total all-prefix score into the present gate unless it is separately proved for the first-transition sum. It is valid to use the maximum of the earlier \(H-W\) bound and the new one when their distinct hypotheses are separately verified.

## A rank-resolved variant

Let \(U_i\) be the actual transition score through rank \(i\) (not a cutoff), and \(N_i>0\) any upper bound on \(n(c_i)\). A rank with \(N_i=0\) cannot carry a retained transition and is omitted. For all rank-\(i\) transitions let \(H_i\) be their total disjoint subtree mass. The same proof using \(B_i\) instead of \(B\) gives
\[
 U_i+\frac{KQ\,U_i^2}{W\,p_{i-1}B_i N_i^2}\le (K B_i-d)H_i.
\]
This variant retains a stronger deficit for low prefix ranks, or drops their term safely before dividing if no positive \(U_i\) can be shown. When only \(\sum_i U_i\ge U\) is known, Cauchy recovers the previous global bound with \(\sum_i p_{i-1}B_i N_i^2\) in the denominator in place of \(S N^2\). To check \(N_i\), one can use the already verified prefix-specific conditioning coefficients in [general inactive transfer](https://github.com/Nara3544/bellam-three-cost-welfare/commit/b4e4179fc4199720af1aaa61d795981387d73d71), or retain the old broad \(K+1\) cap when the shorter-support guarantee is not cached. A finite bound \(p_{i-1}B_i\le B\) gives \(S\le\ell B\) and \(\ell\le k-2\), if no sharper shell bound is available.

## Regression and future numerical use

Run `python3 -B verify_prefix_leakage.py` with assertions enabled. It exactly constructs synthetic descending transition trees for 303 first-prefix transitions and verifies 134 scalar inequalities with Fraction arithmetic. These are identities/bounds checks, not a canonical extremizer search; the analytical argument establishes the model implications. Useful inputs to an interval implementation are positive lower \(U\), upper \(N\), upper \(S\), lower \(KQ\), and upper/lower \(W,H\) from existing radial and flow gates. The direct form keeps signs transparent: use lower \(U,KQ\), upper \(WN^2S\) for the positive debit, and upper \(A\) times upper \(H-W\). The discriminant form needs a preliminary safe nonnegative comparison against \(AH-U\), and sign-safe coefficient choices. No new rectangle coverage count is claimed.
