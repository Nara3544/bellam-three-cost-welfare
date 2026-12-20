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

## Window 129–133

Run verify_upper407.py and verify_129.py with assertions enabled.
Use κ=4.066, δ≤.028, 128 cubic chord steps, N=133 and
denominator 4.037·4.065. The two shift allowances are .077
and .070, with legacy bound .084. Below 20 use .119, then
.0731 below 24 reduced to .0719 for r_lo≥.0221. The mass
floor on [24,30] is 1.42, verified by the same substitution
in verify_band_mass.py as in both integral implementations.
The length floor for the band ending at 29 is .232.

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
