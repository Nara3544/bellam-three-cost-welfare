# Using the projected density at level one

Use LIVE_GAP notation. The finite high value in level units is S+K
and the projected one is (1+p)barX. Thus for a trial D in
{.10,.25,.50,1}, if Δ≤D then

    barX ≥ 1+(pk'+4.037−D)/(1+p) ≥ X,

where X uses upper p and lower k' (k'≤1.63<4.037−D).
We use the trial only when X is at least the previous rounded
exponential floor.

On a noncontact piece of length v with projected profit P constant,
−(log bar x)'=1/P. On contact pieces this derivative is zero by
BRIDGE (1) and P'=−1. The projected inverse derivative is continuous
and ends at one. Hence
Σ v/P=log bar x(d)=log barX−L/p. By the same piecewise estimate
as LIVE_GAP, T≥Σ(v/P)²/2. With t a nonnegative lower bound on
(log X−L/p)₊, this gives pT≥p t²/(2m). Take C to be the larger
of the two rounded tail floors. The implementation uses the first
four positive terms of 2atanh((X−1)/(X+1)), rounded down, and
subtracts an upper bound on L/p.

To remove the condition Δ≤D, first require q_low>L_hi+.01.
Since P₀(1+s)≥q−s, I≤L(p−q+L)/(q−L). Test

    X [R+(1+1/q_low)(L_hi(del+L_hi)/(q_low−L_hi)+C)] ≤ D

with R and del upper bounds for r and p−q. All test operations
round up, treating X and C as the exact chosen constants. If Δ>D
this guarantees Δ≥X[r+(1+1/q)(I+C)] directly. If Δ≤D the same
inequality follows by LIVE_GAP. Only this combined inequality is
used in the integral test. Neither X nor C is used as an independent
bound outside it. Failed trials leave the previous test intact.

## Window 121–124

Use verify_121.py with the ROOT_REFRESH parameters, LIVE_GAP and
this guard. The projection and scalar checks (including chord excess
68209640 trillionths) ran separately from the strengthened integral
test. The regenerated C++ source was byte-identical to the one run.
All nine bands passed, in order:

    7571 10635 1057071 532685 537571 10707 12557 12493 14897

Total 2196187 boxes, 52832233 cells, maximum depth 48.
This excludes inactivity for this window conditional on the same
inputs. Run python3 -B verify_121.py to reproduce both stages.

## Window 125–128

Run python3 -B verify_125.py with the corresponding ROOT_REFRESH
parameters. The 534 records and 144024 cells give a least projection
margin of 406573 trillionths. The 124-step chord excess is 56735668
trillionths. All nine guarded C++ bands passed:

    7291 10137 626695 264787 213215 9405 11999 12583 15091

Total 1171203 boxes, 22512592 cells, maximum depth 44.
Together with UPPER407 and the previous implications this covers
125–128 under the same hypotheses.

The lower constant 4.037 follows from the unrestricted lower
FAMILY endpoint 8015037351341863/10^16 converted to odds, checked
in verify_mean_gap.py. It remains fixed when the finite upper cap
changes. The comparison xp≥massfloor merely selects a trial with
no smaller rounded coefficient. In the Δ>D case xp can exceed
barX. The guarantee concerns the combined inequality only.

## Recomputed mesh for 113–120

Apply ROOT_REFRESH's 24 bisections at every positive original
floor, retaining the 16 midpoint steps. Use UPPER407 at S≥54.
The following columns correspond to verify_117.py and verify_113.py.
The projection checks each cover 534 intervals and 144024 cells.

| Parameter | 117–120 | 113–116 |
|---|---:|---:|
| κ | 4.069 | 4.070 |
| δ ceiling | .031 | .032 |
| N | 120 | 116 |
| chord steps | 116 | 112 |
| excess in trillionths | 57295648 | 21579420 |
| denominator after 4.037 factor | 4.068 | 4.069 |
| shifts | .08525, .0775 | .088, .080 |
| below 20 | .132 | .136 |
| below 24 | .081 | .0836 |
| reduced below 24 | .0796 | .0821 |
| r threshold | .0245 | .0253 |
| projected margin in trillionths | 20636 | 153131 |

Use the ROOT_REFRESH table convention. Initial totals through
24,29,30,32,36,42 are 7084,8573,7749,6893,4750,1409 and
7313,8829,8023,7177,5052,1754 respectively. The optional and
steps lists in each driver give subsequent totals at eighth and
quarter thresholds. The mass floor remains 1.42 on [24,30].
For 113–116 use log(12)<2.486 in the uniform shift estimate,
verified by the same positive exponential polynomial. This change
is solely in the scalar check. These parameter and projection
checks alone do not establish activation.

## Complete run for 117–120

python3 -B verify_117.py passed all stages and all nine bands:

    7883 8855 2099549 851693 650533 12019 13127 12341 14695

Total 3670695 boxes, 114076959 cells, maximum depth 50.
Together with UPPER407 this excludes inactivity for 117–120
under the same assumptions.
