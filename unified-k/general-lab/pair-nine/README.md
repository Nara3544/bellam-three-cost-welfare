# Nine costs: two inactive ranks and six live ranks

## Result and exact scope

At `k=9`, put `j1=2`, `j0=1`, and use the caps of
[general-inactive-transfer](../../nine-lab/general-inactive-transfer/README.md):

\[
T_0=\frac{454362}{100000},\qquad T_1=\frac{448146}{100000},\qquad
\Delta=T_0-T_1=\frac{777}{12500}.
\]

With `eta_1=1/4` and `eta_2=8/27`, exact arithmetic gives

\[
e_1=\eta_2T_1-\eta_1T_0=\frac{38387}{200000}>0,\qquad
 e_2=\eta_2T_1^2-\eta_1T_0^2
 =\frac{7895411703}{10000000000}>\Delta .
\]

Thus both sufficient tests in [the general transfer map](../transfer/README.md)
fail. The required eight-cost `j0=1` pointwise predecessor cube is also absent.

This note proves two more precise statements.

1. **A restricted sign criterion.** On any aligned point, the new-minus-old
   bracket is nonpositive exactly when an explicit ratio `rho_i` is at most an
   explicit threshold `Lambda_i`. In particular, the single coordinate-free
   restriction `rho_i<=Delta/e2` is sufficient. This is a valid restriction on
   the transfer algebra, but it does not supply the missing predecessor cube.
2. **An exact canonical-activity obstruction.** An explicit finite nine-cost
   seller at `K=T1` has exactly two inactive and six live positive ranks. All
   six brackets are strictly positive, and
   `B(T1,2)>B(T0,1)`. Hence pointwise nonpositivity of the transfer bracket,
   and the direct inequality `B(T1,2)<=B(T0,1)`, are false on the actual
   finite-seller canonical-activity domain, not merely on random cube samples.

**This is not a welfare counterexample.** For the displayed seller, the exact
canonical high score and both evaluated majorants are below `1`. The seller is
not shown to be attaining, minimizing, or to satisfy high equality or the
wave3 stationarity variations. Additional attaining-seller restrictions may
remove this point. The result does not obstruct a refined interval proof, an
independent proof of `B(T1,2)<=1`, or a different transfer argument.

## 1. Restricted sign criterion

Use the aligned notation of general-inactive-transfer §§1–2. At live rank `i`,
define

\[
\rho_i=\frac{wAU_i}{m'D_i},\qquad
\Lambda_i=\frac{\Delta(1+G_i/D_i)+e_1w/D_i}{e_2}.
\]

The new-minus-old bracket is

\[
\beta_i=-\Delta(1+G_i/D_i)+e_2\rho_i-e_1\frac{w}{D_i}.
\]

Since `D_i>0` and `e2>0`, multiplication and rearrangement give the exact
equivalence

\[
\boxed{\beta_i\le0\iff \rho_i\le\Lambda_i.}
\]

Moreover `G_i>=0` and `w>=0` imply `Lambda_i>=Delta/e2`. Consequently the
simple restriction

\[
\boxed{\rho_i\le \frac{\Delta}{e_2}
 =\frac{207200000}{2631803901}\approx0.0787292700346218}
\]

is sufficient for `beta_i<=0`, independently of the other aligned coordinates.
This is the new rigorous restricted sign test checked by the script.

## 2. Explicit finite seller

Let `q` be the cumulative seller mass through the second positive cost. Choose
the normalized low masses and costs

\[
Q=\frac{f_0}{q}=\frac45,\quad u=\frac{f_1}{q}=\frac1{100},\quad
 v=\frac{f_2}{q}=\frac{19}{100},\qquad
 c_1=\frac1{10},\quad c_2=\frac15,
\]

so `Q+u+v=1`. For the six live ranks choose

\[
a_i=\frac1{16},\qquad P_i=(1-a_i)P_{i-1}=\left(\frac{15}{16}\right)^i,
 \qquad Y_i=Y=\frac34,\qquad s=1-Y=\frac14 .
\]

Then

\[
q=P_6=\frac{11390625}{16777216},\qquad
 w=uc_1+vc_2=\frac{39}{1000},\qquad
 h=\frac ws=\frac{39}{250},\qquad A=1-h=\frac{211}{250}.
\]

The full cost list is

```text
0, 1/10, 1/5, 19/64, 349/1024, 6259/16384,
110269/262144, 1916179/4194304, 32936989/67108864.
```

The corresponding mass list, using `f_{2+i}=q*a_i/P_i` for the live ranks, is

```text
2278125/4194304, 455625/67108864, 8656875/67108864,
759375/16777216, 50625/1048576, 3375/65536,
225/4096, 15/256, 1/16.
```

The script checks that these masses sum to one and that the first three sum to
`q`. The seller mean and aligned normalized mean are

\[
M=\frac{84070787}{536870912},\qquad
 m'=\frac Mq=\frac1q-1-S+w=\frac{84070787}{364500000},
 \qquad S=\sum_i a_iY_i=\frac9{32}.
\]

### Record blocks and canonical activity

In units of `q`, the raw high profits of the first two positive ranks and every
live rank are respectively

\[
r_1=(Q+u)(1-c_1)=\frac{729}{1000},\qquad r_2=1-c_2=\frac45,
 \qquad r_{\rm live}=Y=\frac34 .
\]

Thus `r1<r_live<r2`: the first record block is exactly `{1,2}`, and the equal
live profits give six singleton live blocks under the least-index convention.
The exact adverse-tie engine returns

```text
theta(1) = 0, 0, 1/4, 19/64, 349/1024, 6259/16384,
           110269/262144, 1916179/4194304.
```

The first low threshold is also directly `1-r2/Q=0`. At `K=T1`, the exact
canonical replay gives zero score at both low thresholds and strictly positive
score at every live threshold. Therefore the activity pattern is exactly two
inactive and six live ranks. The high score is a zero-width rational interval
with diagnostic value

```text
S_high(T1) = 0.775973240112809... < 1.
```

Its exact numerator/denominator SHA-256 is
`b7b6e898247f0615456362bdbeed3a7d806752bc7591010b9d1c2354c43ed894`.

## 3. Positive brackets at that seller

All aligned physical checks pass: `D_i>0`, `G_i>=0`, `U_i>=s`,
`seller.E(U_i)=qD_i`, `0<=rho_i<=1`, and `A U_i/m'>1/T1`. The exact ratios
satisfy `rho_i>Lambda_i` for every rank. Diagnostic values are:

| Rank | `rho_i` | `Lambda_i` | `beta_i` |
|---:|---:|---:|---:|
| 1 | 0.169089650605983 | 0.123661869847344 | 0.0358671031843075 |
| 2 | 0.164294815627578 | 0.115494286265293 | 0.0385300270639575 |
| 3 | 0.159603065793862 | 0.110596146880525 | 0.0386929801116337 |
| 4 | 0.155047490156709 | 0.107618908926919 | 0.0374468175298367 |
| 5 | 0.150641510509213 | 0.105850799409098 | 0.0353641104605533 |
| 6 | 0.146389460311573 | 0.104881593712409 | 0.0327721695713602 |

For example, the first and last brackets are exactly

\[
\beta_1=\frac{12724884998725023}{354778721140000000}>0,\qquad
\beta_6=\frac{25733926166154070891617}{785237184560496640000000}>0.
\]

[results.txt](results.txt) records every exact ratio and bracket. Direct
evaluation of the two majorants gives

\[
B(T_0,1)\approx0.876610028208339,\qquad
 B(T_1,2)\approx0.883569311492202,
\]

and exactly

\[
B(T_1,2)-B(T_0,1)=
\frac{446743928377171386273625511334836505326937}
 {64193956497370862244759039684551736012308480}>0.
\]

The script also checks this difference against the weighted sum of the six
brackets and checks `0<B(T0,1)<B(T1,2)<1`. This last inequality is why the
witness is deliberately **not** presented as a `B_old<=1<B_new` separator or as
a counterexample to the desired welfare bound.

## 4. What happens to the eight-lab pair argument

[eight-lab PAIR_TRANSFER](../../eight-lab/PAIR_TRANSFER.md) bounds
`uv/(Q+u)` by putting `x=Q+u` and using AM–GM:

\[
\frac{uv}{Q+u}=1+Q-x-\frac Qx\le(1-\sqrt Q)^2.
\]

If the required ordered six-live predecessor cone existed at `T0`, substituting
the nine-cost cap `T1` in the same uniform estimate would give slack at least

\[
\Sigma(Q)=\Delta-T_1(1-\sqrt Q)^2.
\]

Its zero is

\[
Q_*=\left(1-\sqrt{\frac{\Delta}{T_1}}\right)^2
 =\left(1-\sqrt{\frac{1036}{74691}}\right)^2.
\]

Integer-square-root enclosures prove `49/64<Q_*<4/5`; more precisely,
`Q_*=0.778324478175112...`. The uniform bound is negative at `Q=3/4` and
positive at `Q=4/5`. This is a statement about the **uniform estimate**, not a
necessary condition for every particular `(u,v)` split. Positive slack would
not replace the missing predecessor cone, and it does not reverse the positive
general-transfer brackets above.

For scalar context only, [CONTACT_MEAN](../../wave3/teamB_localization/CONTACT_MEAN.md)
gives `Q>57/100` for every live count, while the latest
[MASS.md](../MASS.md) Jensen replay gives `1-Q>1/24` in the two-inactive case,
hence `Q<23/24`. The displayed seller has `Q=4/5`, inside those scalar bounds
and above `Q_*`. This does not assert that it satisfies the attaining
hypotheses from which those bounds were derived.

## 5. Reproduction

From this directory:

```sh
python3 -B verify_pair_nine.py
python3 -B ../verify_mass_jensen.py
python3 -B ../transfer/verify_general_transfer.py
python3 -B ../../eight-lab/check_pair_transfer.py
python3 -B ../../wave3/teamB_localization/verify_contact_mass.py
```

The new checker uses only exact `Fraction` and integer-square-root arithmetic
for assertions; floats appear only in diagnostic printouts. It imports the
read-only [exact canonical engine](../../breaker/canonical_k.py). The pinned
replays passed with `PASS 22519`, `PASS contact 1199`, the mass-Jensen floors
`1/53` and `1/24`, and all general-transfer and eight-lab pair-transfer checks.
No predecessor cone, global minimization, or attaining-seller claim is replayed
or inferred.
