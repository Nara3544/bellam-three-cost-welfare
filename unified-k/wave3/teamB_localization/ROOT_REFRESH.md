# Recomputing the projected profit floors after subdivision

Use PREFIX_MEAN and SLOPE_TRIALS. In the original refined
mesh construction the left endpoint of a subinterval can
increase, but the old positive profit floor only decreases
when it fails the new Taylor test. This can leave a valid
yet unnecessarily small floor. For 32<S≤36 recompute each
positive original floor from scratch. At endpoint t search
the integer interval [0,L−t] for 24 bisections, retaining
a positive candidate only if the cap-adjusted root(L,t,p)
check succeeds. Zero has the same interpretation as in
PROJECTED. Midpoints still use 16 bisections. The full
PROJECTED check verifies every proposed record again,
so this argument needs no optimality or monotonicity
property of the search. Use the right record at a shared
endpoint. At S=32 both adjacent band checks apply.

## Reading the error tables

All three windows follow SHORTER_FLOOR and PREFIX_MEAN. In
units of 10⁻⁵ the original projected records include 3000,
3000 and 1000 at the band ends 24, 29 and 30 respectively.
The script dictionaries give additions to these values.
The tables below include both parts. For instance, in the
129–133 window 4369+3000=7369, 5402+3000=8402 and
6064+1000=7064. Each replacement on [29,30] similarly
subtracts 1000 for the projection and uses the total in the
optional integral. For all later bands the base error is zero.

## Window 129–133

Run verify_upper407.py and verify_129.py with assertions enabled.
Use κ=4.066, δ≤.028, 128 cubic chord steps, N=133 and
denominator 4.037·4.065. The two shift allowances are .077
and .070, with legacy bound .084. Below 20 use .119, then
.0731 below 24 reduced to .0719 for r_lo≥.0221. The mass
floor on [24,30] is 1.42, verified by the same substitution
in verify_band_mass.py as in both integral implementations.
The length floor for the band ending at 29 is .232. For the
band ending at 36 the coarse and final floors are .104 and .164.

Totals in units of 10⁻⁵ have initial values 7369, 8402, 7064,
6232, 3900 and 378 through the band ending at 42. The later
two are zero. In order of increasing S use the following
substitutions, retaining the previous value until the given
threshold. All thresholds are checked against the actual mesh.

| Band | S thresholds | New totals |
|---|---|---|
| [29,30] | 29+i/8 for i=1,…,7 | 6966,6862,6753,6639,6520,6396,6267 |
| [30,32] | 30.5,31,31.25,31.5,31.75 | 5672,5568,5204,4821,4418 |
| [32,36] | 32.25,32.5,32.75,33,33.5,34 | 3500,3050,2600,2100,1100,100 |

Projection gives 534 intervals and 144024 cells with least
margin 952270 trillionths. The chord excess is 24984504
trillionths. The earlier construction failed to resolve
[32,36]. The refreshed test on this band gives 11929 boxes.

## Smaller trial windows

The same proof and mass floor 1.42 apply with the following
changes. The thresholds for each list remain those above,
including eighths on [29,30]. Run verify_125.py and
verify_121.py respectively. A projection or chord check
alone does not establish activation.

| Quantity | 125–128 | 121–124 |
|---|---:|---:|
| κ | 4.067 | 4.068 |
| δ ceiling | .029 | .030 |
| denominator after factor 4.037 | 4.066 | 4.067 |
| N | 128 | 124 |
| chord steps | 124 | 120 |
| chord excess in trillionths | 56735668 | 68209640 |
| shifts | .07975, .0725 | .0825, .075 |
| legacy linear bound | .087 | .090 |
| below 20 | .124 | .128 |
| below 24 | .0757 | .0783 |
| reduced error and minimum r | .0744 at .0229 | .077 at .0237 |
| length at 29, coarse and final | .140, .230 | .138, .229 |
| length at 36, coarse and final | .104, .164 | .104, .162 |
| initial totals | 7586,8655,7325,6502,4200,743 | 7802,8907,7586,6771,4500,1070 |
| replacements through 30 | 7227,7125,7017,6904,6786,6663,6535 | 7489,7388,7281,7169,7052,6930,6804 |
| replacements through 32 | 5945,5847,5484,5103,4703 | 6219,6125,5765,5386,4988 |
| replacements through 36 | 3800,3350,2900,2400,1400,400 | 4100,3650,3200,2700,1700,700 |
| minimum projected margin in trillionths | 406573 | 87489 |

Both projection replays covered 534 records and 144024 cells.
The separate integral runs on [32,36] passed with 14671 and
19535 boxes, respectively.

## Complete verification for 129–133

The full verify_129.py C++ replay passed all nine bands.
Counts in order are

    7153 10731 1195829 924897 1653513 11929 12233 13541 16087

with 3845913 boxes, 109715099 cells and maximum depth 54.
They agree with the earlier eight unchanged bands and the
separate refreshed [32,36] run. This excludes inactive
extremizers for 129–133 under the cited dependencies. Use
replay_activation.py 129 for the paired arithmetic check.
