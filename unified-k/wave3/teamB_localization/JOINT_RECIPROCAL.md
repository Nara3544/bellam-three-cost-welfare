# A joint bound on the first-level weighted score

Use the DUAL_GAP normalization. Write z_i for live gain divided by
D, V_i=1−Σz_j+Σ_{j<i}z_j, ℓ_i for the first-level denominator
divided by D, r_i for the corresponding high profit divided by D
and α_i=n_i/B. Then ℓ_i+r_i≤V_i≤1 and Σz_i/r_i≤a, where a is
the full hazard ceiling. Set w_i=α_i z_i and Z=Σw_i. Assume
4.037≤K≤B−1≤4.1, α_i≥.15, Z≥.22. Use any applicable row:

| S minimum | V minimum | c | λ |
|---:|---:|---:|---:|
| 26 | .67 | .41 | .50 |
| 27 | .68 | .42 | .55 |
| 28 | .70 | .43 | .60 |

Let f≤min(.07,Σz_i−Z) be nonnegative and put A=5−4c.
If j₀ and j are the HARMONIC full and weighted reciprocal floors
(including AM–GM but before any triangle), then

    Σ w_i/ℓ_i ≥ A [j+1.55 λ f²/(2(1−λ))] + (4+4c) j₀ − 4a.

In particular multiply this by B before inserting it as the
first-level term in OVERLAP's radial inequality. Take the maximum
with the previous estimate. No hazard debit for unused gain is
taken here. The second-level term continues to use the old mass
floor, so there is no circular strengthening.

## Proof

Let e=Σ z_i(λ−α_i)₊. The DUAL_GAP triangle proof gives

    Σ w_i/V_i ≥ j + 1.55 [λ f²/2−fe]/(1−λ).

Indeed V_i≤1−Z+Σ_{j<i}w_j and also obeys the second bound there.
The triangle ends by Z since λΣz_i≤Z+e. For λ≤.60 the denominator
mean in that proof is at most .78+.07/6, whose inverse square
exceeds 1.55. The full reciprocal Σ z_i/V_i is at least j₀.

For each i set u=ℓ_i/V_i. We prove

    α/u + 4/(1−u) ≥ Aα + 4+4c + A·1.55·.07 (λ−α)₊/(1−λ).

For α≥λ the left side is at least (√α+2)², and
√α≥c+(1−c)α follows from √λ≥c/(1−c) and α≤1.
For α in a bin [g,h] below λ, the frozen score inequality
Bα≥K(1−1/(Sℓ_i)) gives u≤d=1/[S_min V_min (1−5.1h/4.037)].
The checker verifies Ad≤1, so the residual is increasing in α
at fixed u. Substitute g. The minimum on 0<u≤d occurs at d if
4d²≤g(1−d)², otherwise use the unrestricted minimum (√g+2)².
The integer square root rounds down. Run python3 -B
verify_joint_reciprocal.py for all 350+400+450 rational bins.

Multiply by z_i/V_i. Since r_i≤V_i(1−u), the left side is at
most w_i/ℓ_i+4z_i/r_i. The last term pays at least
A·1.55·f e/(1−λ) after summation since V_i≤1. Substitution
proves the claim.

In joint_reciprocal.py, rawScore and alphaMin are saved before
the older trials. rat bounds Z below and 1−J/S bounds V_i below
(using actual J and S). Use upper J and lower S in the guard.
All positive contributions round down, and haz is rounded up.

## Applications

Use verify_110.py and verify_113.py with KERNEL_PRICE, CLIPPED_GAP
and PROJECTED_MASS. Use FINITE_MASS only in verify_110.py.
The scalar and projection checks were run separately from these
nine-band tests. Both regenerated engines in each window compared
byte for byte with the inputs to the new integral tests.

* 110–112, C++ boxes by band:
  5795 8141 290451 168215 177689 13065 8789 6777 7169.
  Total 686091 boxes, 10383488 cells, maximum depth 43.
* 113–116, C++ boxes by band:
  5631 7781 231385 113483 106605 11021 8431 6857 7237.
  Total 498431 boxes, 6783221 cells, maximum depth 42.

Both passed. With UPPER408 for 110–112 and UPPER407 for 113–116
this excludes inactive extremizers there under the previous
hypotheses. Neither run depends on BUYER_CEILING.

End-to-end replays of verify_110.py and verify_113.py subsequently
passed, including the respective projection and chord checks.
