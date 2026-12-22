# Low-prefix envelope for exactly two inactive positive costs

**Scope.** This note continues the follow-up in
[mean-tangent-ties](../mean-tangent-ties/README.md): exactly two inactive
positive costs \(c<b\), an arbitrary live suffix, adverse least-acceptance
ties, and the high-contact property of \(b\) from
[LIVE_BLOCK](../../wave3/teamB_localization/LIVE_BLOCK.md). It derives an
explicit low-prefix running maximum, computes both low cutoffs at every parent
\(v>b\), and gives a concave closed form for the low transition charge in the
\(b\)-dominated regime. All algebra and all displayed physical examples are
replayed exactly in [verify_low_two_envelope.py](verify_low_two_envelope.py).

Write \(q=f_0\), \(p=f_c\), \(s=f_b\), \(F_1=q+p\), \(F=F(b)=q+p+s\),
\(W=pc+sb\), and let \(M\) be the **global** seller mean. Put
\[
r=\frac pq,\qquad h=\frac{M}{qK}.
\]
The attaining-seller hypothesis \(h<c\) from INACTIVE_TRANSFER is assumed
where stated. It makes the zero-score interval exactly \(0\le v\le h\) and
makes the first-cost score \(n(c)=K-M/(qc)\) strictly positive.

Status labels: `[EXACT]` = proved and checked in exact rational arithmetic;
`[OBSTRUCTION]` = exact counterexample to a proposed shortcut; `[OPEN]` = not
settled here. **No displayed seller is claimed to be attaining, minimizing, or
a welfare counterexample.** In particular, the tangent computations below are
for the low transition charge, not a claimed derivative of the full high
score.

## 1. Explicit running maximum on \(c\le v\le b\)

For \(0<v\le c\), there are no positive-cost children and
\[
n(v)=\left(K-\frac{M}{qv}\right)_+ .
\]
For \(v\in[c,b]\), put
\[
x=v-c,\qquad X=b-c,\qquad E(x)=qc+(q+p)x,\qquad
\theta(x)=\max(0,c-rx).
\]
Only the \(c\)-child enters. Define
\[
x_h=\frac{c-h}{r}>0,\qquad Y=\min(X,x_h).
\]
On \(0\le x\le x_h\), we have \(\theta=c-rx\ge h\), so
\(n(\theta)=K-M/(q\theta)\) (zero at \(x=x_h\)). The raw source is therefore
\[
\Psi(x)=K+\frac{Kpx}{E(x)}-\frac{Mc}{E(x)(c-rx)}.
\]
On \(x_h\le x\le X\), the child score is clipped to zero and the raw source is
\[
R_0(x)=K-\frac{M}{E(x)}.
\]
The two expressions agree at \(x_h\). If \(X<x_h\), only the \(\Psi\) branch
occurs on the physical interval.

### 1.1 The derivative quadratic and its roots

On the \(\Psi\) branch, exact differentiation gives
\[
\Psi'(x)=\frac{Kpqc}{E(x)^2}
 +\frac{Mc\,[qc-2r(q+p)x]}{E(x)^2(c-rx)^2}.
\]
Thus \(E^2(c-rx)^2\Psi'(x)=Q(x)\), where
\[
\begin{aligned}
Q(x)&=Ax^2+Bx+C,\\
A&=Kpqcr^2,\qquad
B=-2rc\,[Kpqc+M(q+p)],\qquad
C=qc^2(Kpc+M).
\end{aligned}
\]
Put \(H_*=Kpc\) and \(\rho=M/H_*=h/(rc)\). The discriminant is strictly
positive:
\[
B^2-4AC
 =4q^2r^2c^2M\left[H_*(1+2r)+M(1+r)^2\right]>0.
\]
With
\[
\delta=\rho(1+2r)+\rho^2(1+r)^2,
\]
the two roots are
\[
\boxed{\;
x_\pm=\frac cr\left(1+\rho(1+r)\pm\sqrt\delta\right).\;}
\]
The identities
\[
(1+\rho(1+r))^2-\delta=1+\rho,\qquad
\delta-\rho^2(1+r)^2=\rho(1+2r)
\]
prove the ordering
\[
0<x_-<x_0:=\frac cr<x_+.
\]
Since \(Y<x_0<x_+\), **only \(x_-\) can lie on the actual positive-child
segment**. The larger root is irrelevant to the clipped canonical envelope.

### 1.2 Exact sign test and running maximum

Because \(Q(0)=C>0\) and \(Y<x_+\), the sign of \(Q(Y)\) settles the whole
segment:

- **If \(Q(Y)\ge0\)**, then \(Y\le x_-\). Hence \(\Psi\) is nondecreasing on
  \([0,Y]\). Since \(R_0\) is strictly increasing and joins continuously at
  \(x_h\), the raw source is nondecreasing on all of \([0,X]\), and
  \(n(c+x)\) equals that raw source. This condition is also necessary for raw
  monotonicity under \(h<c\).
- **If \(Q(Y)<0\)**, then \(x_-<Y\). The raw source increases on
  \([0,x_-]\) and decreases on \([x_-,Y]\). Put \(N_*=\Psi(x_-)\). The exact
  envelope is
  \[
  n(c+x)=
  \begin{cases}
  \Psi(x),&0\le x\le x_-,\\
  N_*,&x_-\le x\le Y,\\
  \max(N_*,R_0(x)),&Y\le x\le X,
  \end{cases}
  \]
  where the last line occurs only when \(Y=x_h<X\).

In the last case there is an explicit catch-up point when \(N_*<K\):
\[
E_c=\frac{M}{K-N_*},\qquad
x_c=\frac{E_c-qc}{q+p}.
\]
The envelope is flat until \(x_c\) and follows \(R_0\) afterward, provided
\(x_c\le X\); otherwise it remains flat through \(b\). If \(N_*\ge K\), then
\(R_0<K\le N_*\), so no catch-up occurs. Thus endpoints alone are not a valid
substitute for the running maximum: one must include \(x_-\) and, when
relevant, \(x_c\). The sign test itself needs only rational arithmetic; the
square root is needed only to locate or evaluate the interior peak.

### 1.3 Exact obstruction to endpoint-only evaluation

Take
\[
c=(0,\tfrac14,\tfrac12,\tfrac34),\qquad
f=(\tfrac18,\tfrac18,\tfrac12,\tfrac14),\qquad K=60.
\]
Then \(M=15/32\), \(h=1/16<c\), \(r=1\), \(\rho=1/4\), \(\delta=1\), and
\(x_-=1/8\). The exact values are

| \(x\) | \(v=c+x\) | raw source | canonical \(n(v)\) |
|---:|---:|---:|---:|
| \(0\) | \(1/4\) | \(45\) | \(45\) |
| \(1/8\) | \(3/8\) | \(60\) | \(60\) |
| \(3/16\) | \(7/16\) | \(54\) | \(60\) |
| \(1/4\) | \(1/2\) | \(55\) | \(60\) |

Here \(N_*=K\), so there is no catch-up. The two low root cutoffs are zero,
the live root cutoff is \(2/3\) with positive score, and \(b\) has high
contact. `[OBSTRUCTION]` This proves that raw monotonicity and endpoint-only
running maxima are false in general. This small example has \(K=60\), outside
the nine-cost cap, and is not claimed to be attaining.

### 1.4 The same obstruction at \(K=T_1\) with nine costs

Let \(T_1=448146/100000\) and take the nine-cost seller
\[
\begin{aligned}
c={}&(0,\ \tfrac3{55},\ \tfrac1{11},\
 \tfrac{9973}{90000},\ \tfrac{4991}{45000},\
 \tfrac{9991}{90000},\ \tfrac{10009}{90000},\
 \tfrac{5009}{45000},\ \tfrac{10027}{90000}),\\
f={}&(\tfrac4{11},\ \tfrac12,\ \tfrac{59989}{440000},\
 \tfrac1{240000},\ \tfrac1{240000},\ \tfrac1{240000},\
 \tfrac1{240000},\ \tfrac1{240000},\ \tfrac1{240000}).
\end{aligned}
\]
The six live atoms are symmetric about \(1/9\), with deviations
\(\pm j/10000\), \(j=1,2,3\), and equal masses. Consequently
\[
M=\frac{864011}{21780000},\qquad
r=\frac{11}{8},\qquad
h=\frac{4320055}{177465816}<c.
\]
The exact engine returns zero cutoffs for ranks \(c,b\), strictly positive
zero-width score intervals for all six live cutoffs, and
\((1-b)F=39999/44000\), which dominates every live root profit. Thus this is
an exact two-inactive/six-live physical activity example at \(K=T_1\).

For this seller,
\[
Y=\frac{26799493}{1220077485},\qquad Q(Y)<0.
\]
The exact root enclosure places \(x_-\) between \(3/200\) and \(1/50\).
At the corresponding rational points,
\[
\Psi(\tfrac3{200})
 =\frac{10121604577}{2842317000}
 \approx3.56104001665
\]
at \(v=153/2200\), while
\[
\Psi(\tfrac1{50})
 =\frac{2831639477}{801465000}
 \approx3.53307939461
\]
at the later value \(v=41/550\). The earlier feasible raw value is strictly
larger. The engine's rigorous envelope interval at the later point has lower
endpoint approximately \(3.57396164279\), strictly above both displayed raw
values. `[OBSTRUCTION]` Raw monotonicity and endpoint-only evaluation therefore
fail even at the nine-cost cap with exactly two inactive and six live ranks.
This is an activity-domain counterexample, not an attaining-seller or welfare
counterexample.

For comparison, the physical pair-nine seller has \(Y=X=1/10\) and \(Q(Y)>0\);
the verifier checks that its raw source is monotone throughout \([c,b]\).

## 2. Both low cutoffs at a parent \(b<v\le1\)

Define the low bid profits
\[
A_c(v)=(v-c)F_1,\qquad A_b(v)=(v-b)F,\qquad A_0(v)=vq.
\]
High contact at \(v=1\) implies, for every live cost \(c_i<v\),
\[
A_b(v)-(v-c_i)F_i
 =\big[(1-b)F-(1-c_i)F_i\big]+(1-v)(F_i-F)\ge0.
\]
Hence the suffix maxima needed for the two low cutoffs are
\[
B_c(v)=\max(A_c(v),A_b(v)),\qquad B_b(v)=A_b(v).
\]
The live suffix no longer enters these two cutoffs.

Define the crossing value
\[
v_*=\frac{bF-cF_1}{s}=b+\frac{(b-c)F_1}{s},
\qquad\text{so}\qquad A_b(v)-A_c(v)=s(v-v_*).
\]
The exact adverse-tie cutoffs are then:

| Regime | \(\theta_c(v)\) | \(\theta_b(v)\) |
|---|---|---|
| \(b<v\le v_*\), \(A_c\ge A_b\) | \(\max(0,v-A_c/q)=\max(0,c-r(v-c))\) | \(v-A_b/F_1\in[c,b]\) |
| \(v>v_*\), \(A_b>A_c\) | \(\max(0,v-A_b/q)\) | \(\max(0,v-A_b/q)\), equal to \(\theta_c\) |

In the second regime the common positive cutoff is strictly below \(c\).
At \(v=v_*\), the largest qualifying lower index is \(r=1\), so
\(\theta_b(v_*)=c\). Immediately to the right, that qualifier fails and
\(\theta_b=v-A_b/q<c\). Thus \(\theta_b\) can jump **downward** at the
crossing, while \(\theta_c\) is continuous. The verifier reproduces this jump
on pair-nine at \(v_*\approx0.626315789474\) and checks both formulas at 21
parents. `[EXACT]` No derivative through this tie is asserted without a
separate one-sided admissibility argument. At \(v=b\), the \(b\)-gain is zero
and the table is interpreted as a right limit.

## 3. Low transition charge

The low numerator at a parent \(b<v\le1\) is
\[
L(v)=p(v-c)n(\theta_c(v))+s(v-b)n(\theta_b(v)).
\]
It depends only on \((q,p,s,c,b,M,K,v)\) once high contact holds; no live
count or live cost enters the formulas below.

### 3.1 \(c\)-dominated regime

Here \(\theta_b\in[c,b]\). Put
\[
D_1=q\theta_c=qc-p(v-c),\qquad G_1=p(v-c)=qc-D_1.
\]
If \(\theta_c>h\), then
\[
L_1:=p(v-c)n(\theta_c)
 =(qc-D_1)\left(K-\frac{M}{D_1}\right);
\]
otherwise \(L_1=0\). On the positive branch, AM–GM gives
\[
L_1\le\left(\sqrt{Kqc}-\sqrt M\right)^2.
\]
For the second term, monotonicity of the envelope gives
\[
0\le L_2:=s(v-b)n(\theta_b)\le s(v-b)N_b,\qquad N_b:=n(b),
\]
where \(N_b\) is computed explicitly by Section 1, including its interior
peak if present. Consequently a valid low-only bound in this regime is
\[
\boxed{\;L(v)\le\left(\sqrt{Kqc}-\sqrt M\right)^2+s(v-b)N_b.\;}
\]
The verifier checks the exact first-charge identity, the AM–GM inequality,
and this bound on pair-nine. This bound is conservative; it does not assert
that the second term is tangent-invariant.

### 3.2 \(b\)-dominated regime: a concave exact charge

Suppose \(A_b>A_c\) and the common cutoff \(\theta\) satisfies \(h<\theta<c\).
Define
\[
H=F-q=p+s,\qquad D=q\theta=vq-A_b=bF-Hv,
\]
\[
G=p(v-c)+s(v-b)=Hv-W,\qquad
A=bF-W=qb+p(b-c).
\]
Then
\[
D+G=A,\qquad G=A-D>0,\qquad n(\theta)=K-\frac MD,
\]
and therefore
\[
\boxed{\;
L=(A-D)\left(K-\frac MD\right)
 =KA+M-KD-\frac{MA}{D}.\;}
\]
The positive-charge interval is \(M/K<D<A\). The endpoints have the natural
meanings \(D=M/K\iff\theta=h\) (zero score) and \(D=A\iff G=0\) (zero gain).
Since \(h<c<b\),
\[
\frac MK=qh<qb<A,
\]
so this interval is nonempty.

The charge is strictly concave in \(D\):
\[
\frac{d^2L}{dD^2}=-\frac{2MA}{D^3}<0.
\]
AM–GM gives the rigorous, live-count-independent bound
\[
KD+\frac{MA}{D}\ge2\sqrt{KMA},
\]
hence
\[
\boxed{\;
0\le L\le L_{\max}:=\left(\sqrt{KA}-\sqrt M\right)^2,
\qquad
L_{\max}=KA+M-2\sqrt{KMA}.\;}
\]
Equality in the algebraic arc occurs at
\[
D_*=\sqrt{\frac{MA}{K}},
\]
which lies between \(M/K\) and \(A\). This is an upper bound on the **low
numerator only**; it is not yet a bound on the full score or on \(L/E(v)\).

### 3.3 Signed mean-preserving tangent: exact sign threshold

Use the addendum's positive orientation on costs \((0,c,b)\):
\[
(dq,dp,ds)=(b-c,-b,c)=:(X,-b,c).
\]
It preserves total mass, the low first moment \(W\), \(F\), and the global
mean \(M\) exactly. Therefore \(A=bF-W\) is fixed. Since \(H=F-q\),
\[
\frac{dH}{d\varepsilon}=-X,\qquad
\frac{dD}{d\varepsilon}=Xv.
\]
On any interval where the strict \(b\)-regime and \(h<\theta<c\) persist,
\[
\boxed{\;
\frac{dL}{d\varepsilon}
 =Xv\left(-K+\frac{MA}{D^2}\right).\;}
\]
Thus
\[
\frac{dL}{d\varepsilon}\ \begin{cases}
>0,&D^2<MA/K,\\
=0,&D^2=MA/K,\\
<0,&D^2>MA/K.
\end{cases}
\]
For a finite perturbation \(\varepsilon\), the exact replay identity is
\[
\frac{L(\varepsilon)-L(0)}{\varepsilon}
 =Xv\left[-K+\frac{MA}{D(D+Xv\varepsilon)}\right].
\]
Under the positive orientation \(D\) increases, so the derivative can change
from positive to negative at \(D_*\). There is no universal sign.

### 3.4 Exact opposite signs in one capped physical seller

Take
\[
c=(0,\tfrac13,\tfrac9{20},\tfrac23),\qquad
f=(\tfrac12,\tfrac1{1000},\tfrac{449}{1000},\tfrac1{20}),
\qquad K=T_1.
\]
The two low root cutoffs are zero, the live cutoff has positive score, and
\((1-b)F=209/400\ge1/3\), so high contact holds. At both parents below, the
strict \(b\)-regime and \(h<\theta<c\) hold, and
\(A=13507/60000\).

| \(v\) | \(\theta\) | \(D\) | exact \(L\) | sign of \(D^2-MA/K\) | \(dL/d\varepsilon\) |
|---|---|---|---|---|---|
| \(3/5\) | \(63/200\) | \(63/400\) | \(114434975429/567000000000\approx0.201825\) | \(4183521613/322665120000>0\) | \(-4183521613/25515000000\approx-0.163963\) |
| \(29/40\) | \(81/400\) | \(81/800\) | \(24306113531/91125000000\approx0.266734\) | \(-2051073503/1290660480000<0\) | \(416367921109/7085880000000\approx0.0587602\) |

For each parent, the verifier recomputes the charge from the canonical engine
at \(\varepsilon=\pm10^{-4}\) and \(\varepsilon=\pm10^{-6}\), and every finite
difference equals the displayed exact finite-perturbation identity.
`[OBSTRUCTION]` A universal sign for the signed tangent low charge is false,
even at \(K=T_1\) and away from cutoff ties. This does **not** exhibit a
full-score stationarity violation.

## 4. What is useful for nine or many \(k\), and what remains open

The following tools are independent of the number of live ranks:

1. The rational sign test \(Q(Y)\ge0\) for low raw monotonicity, and the
   explicit \(x_-\)/\(x_c\) running maximum when it fails.
2. The two-regime low-cutoff formulas under high contact.
3. The \(c\)-regime bound using \(N_b\), and the \(b\)-regime exact concave
   charge with bound \((\sqrt{KA}-\sqrt M)^2\) and tangent threshold
   \(D^2=MA/K\).

To turn these into a full attaining-seller exclusion, one must still control
the denominator and live-child feedback, prove cutoff admissibility on the
chosen tangent side, and use the attaining high-equality conditions. The
follow-up's invariance of live-edge cutoffs and of the pruned score does not
by itself supply those steps. In particular, this note does **not** claim
full stationarity at cutoff ties or at any attaining profile.

`[OPEN]` Whether the concave low-charge bound is strong enough to exclude the
two-inactive attaining \(k=9\) branch, and how to sharpen the
\(c\)-regime \(N_b\) bound without losing cutoff admissibility, remain open.

## 5. Reproduction

```sh
cd unified-k/general-lab/low-two-envelope
python3 -B verify_low_two_envelope.py
```

Run without `-O`. The script uses only the Python standard library plus a
read-only import of `unified-k/breaker/canonical_k.py`. Proof assertions use
exact `Fraction` arithmetic and integer-square-root enclosures; floats appear
only in diagnostics. It checks 60 exact derivative/root cases, both physical
interior-peak examples, pair-nine monotonicity, 21 parent cutoff replays and
the qualifier jump, both charge regimes and AM–GM bounds, and eight exact
two-sided tangent finite replays. Output is pinned in
[results.txt](results.txt). No git operations or delegated workers were used;
only this directory was written.
