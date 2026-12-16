# Conditional local certificate for the six-cost equal-profit family (v1)

This note concerns the genuine best-reserve ratio \(F=B/(B+L)\) of the **six-cost witness family**, not unrestricted six-cost seller distributions. The statement about the global family value is still conditional on its minimizer lying in the small box below. The published [fine localization](DIAGONAL-FINE.md) and [integrated audit](DIAGONAL-AUDIT.md) discharge that condition.

## Coordinates and recurrence

Use \((a_0,\ldots,a_4,x)\in(0,1)^6\), \(P_j=\prod_{i<j}(1-a_i)\), \(q=P_5\). The seller has cost \(0\) with mass \(q\), and positive costs \(c_i=1-P_{i+1}x\) with masses \(q a_i/P_{i+1}\). The root buyer is \(1\), weight \(1\); the same threshold-tree loss balancing as the five-cost witness works for any count. In coordinates \(v=1-P_jx(1-z)\) with row \(j\), the scaled gain at nonroot \(v\) is \(e_j(z)=1-x+x(\sum_{i<j}a_i+z)\). For every \(i<j\), put \(r=(1-z)\prod_{i<u<j}(1-a_u)\), \(g=a_i x(1-r)\), and insert child \((i,a_i r)\) with weight \(w g/e_i(a_i r)\). The root has \((j,z)=(5,1)\); the edge \(g=0\) can be kept symbolically with zero weight. Every denominator is positive in the open cube because it is at least \(1-x>0\). There are 16 nonroot buyers with positive multiplicity generically (17 total). Its aggregate mean is \(M=1-q(1+x\sum_i a_i)\). Then \(B=1+M\sum w_\mathrm{nonroot}\) and \(L=q\sum w_\mathrm{parent}g\). At reserve 0, every edge counts once as a lost marginal gain; at any later reserve the extra gains that are no longer missed are balanced by equal lost gains of shutdown children, and adverse threshold ties only add losses. Therefore \(B/(B+L)\) is the optimal-reserve ratio for each family member, rather than merely a particular reserve score.

For the six rational witness coordinates \((68649787158,88102834782,101393447721,110949417010,119018257556,908703919160)/10^{12}\), independent exact reserve enumeration gave 19 cutpoints, 38 probes and ratio in \((0.825755239738097308047642,0.825755239738097308047643)\), matching recurrence. This is a strict unrestricted upper bound, not an unrestricted lower one.

## Small box and exact lower test

Divide the following endpoints by \(2^{17}\) in variable order \((a_0,a_1,a_2,a_3,a_4,x)\):

    [8997,9000] [11546,11549] [13288,13291] [14541,14544]
    [15598,15601] [119104,119107].

The accompanying checker evaluates \(F\) with second-order interval automatic differentiation, signed integer endpoints on a \(2^{-224}\) grid, and monotone outward reciprocal on positive denominators. On the box expanded by one tick on all sides, it encloses the Hessian of \(F\) after congruence by the fixed, nonsingular upper-triangular integer matrix
\[
 A=((672,-206,-204,-177,-153,-248),(0,816,-292,-252,-216,-149),
 (0,0,953,-294,-250,-82),(0,0,0,1066,-279,-49),
 (0,0,0,0,1159,-31),(0,0,0,0,0,695)).
\]
The smallest row diagonal minus the sum of off-diagonal absolute upper bounds is at least \(508797761641/10^6\), and \(\|A\|_F^2=5643093\). The elementary symmetric diagonal dominance bound thus implies \(\nabla^2F>I/20\) in original coordinates. Using a fixed rational probe \(c\) in the small box, strong convexity gives \(F(v)\ge F(c)-10\|\nabla F(c)\|^2\) throughout the box. Its minimum is at most \(F(c)\). The checker bounds these two quantities between integers

    82575523973809726388086715745001257022322175013792
    82575523973809726388086715745001257022322175013793

divided by \(10^{50}\), and proves \(20\|\nabla F(c)\|<10^{-53}\). Any stationary solution in the expanded box is unique and within \(10^{-53}\) of \(c\). Such a stationary point also exists in the small box: at its boundary, \(\|v-c\|>10^{-6}\) by direct checking of the dyadic coordinates, and the integrated Hessian lower test gives \(F(v)>F(c)\); hence the compact-box minimum is interior. This need not be the global equal-profit family minimum until the larger localization box is certified outside this small box.

Replay under Python 3.10+ (standard library only) from verify_diagonal_hessian.py, with assertions enabled. The witness enumeration was separate; the local Python test itself performs no optimizer calls.
