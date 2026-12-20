# Conditional upper chord and pause checkpoint

Use JOINT_RECIPROCAL and COUPLED_PRICE. Assume p≥18, L≥.30,
Q≥.96, S≤32, K≤4.1, B≥1+K. For a first-level maximizing
node v let X=E(v)/(Fy)=Sℓ. The frozen recursion and monotonicity
of every child score give Qv n(v)≤K y(X−1) by moving the
positive-cost terms to the left. If v≤b then E(v)/F≤v.
Otherwise high contact at b gives F(t)/F≤(1−b)/(1−t) above b.
Integrating from b to v gives
v/y≥1+L+p(1−exp(−(X−1−L)/p)), using b/y≥1+L.

When u=ℓ/V≤.34 we have X≤10.88. Put x=(10.88−1.3)/18.
The decreasing ratio (1−exp(−t))/t on [0,x] is at least
g=1−x/2+x²/6−x³/24 by Taylor. Thus v/(yX)≥g+(1−g)1.3/10.88
in both cases. Substitution yields α=n(v)/B≤.95.

For t=19/8 replace the lower chord of √α by .565α+.437
on [.64,.95] (concavity). Above .95 we have u>.34, so
α/u+t²/(1−u) is increasing there in u. At u=.34 check the
affine inequality against α+t²+2t(.565α+.437) at .95 and 1.
Below .64 repeat HIGH_TRIALS with SV≥21.40, rat≥.222,
α≥.22 and f capped at .056. Run python3 -B score_ceiling.py.
This checks only the rational constants and 420 bins.
No integration or independent review of this lemma yet.

At pause the conditional activation threshold remains 110.
The 87–90 and 91–97 runs were incomplete. The baseline 98–109
run failed on [30,32]. Neither additional trial run was complete.
The 110,117,121,129 Python comparisons were interrupted.
Resume from ACTIVE_REDUCTION and HIGH_TRIALS. Diagnostic points
do not establish full coverage.
