# Witness-cap directed first-drop transcript

This is the observed same-source native cover at \(K_+=454362/100000\), not a restatement of the lower milestone's count. It proves directed interval signs under the archived arithmetic contract, not a standalone formal proof of the inherited structural results.

- Source: `verify_order_split_witness_cap.cpp`.
- SHA-256: `fd0c8fd9a41499d6c8b7ddc57e70b6f70b07a0349cb1fe68e4c5db2dd24dbe4d`.
- Compared with the [earlier audited bit-directed lower-milestone source](https://github.com/Nara3544/bellam-three-cost-welfare/blob/f5bf2fd4ac0f9996ac5191cd4284eb4963d4b139/unified-k/eight-lab/order-split-milestone/verify_order_split_milestone_directed_bits.cpp), only the lead comment and exact fixed cap initializer change.
- Native build: Linux x86_64, Debian g++ 14.2.0-19 / GNU assembler and linker, `-std=c++17 -O3 -ffp-contract=off -fno-pie`, with default no-fast-math. The sandbox run used assembly to an anonymous in-memory executable and invoked each slice through Python 3.12.16 `subprocess.run(check=True)`. Ordinary compiler and file replay use the same source/arithmetic.
- Runtime requires IEEE binary64 layout, nearest rounding, FLT_EVAL_METHOD=0, no contraction or reassociation, gradual subnormal inputs and outputs (no FTZ/DAZ). The executable checked floating-point mode/layout at startup for each slice; layout and smallest-normal-half tests passed. Audited exact Fraction checks for the \(\log 2\) bracket and degree-23 positive atanh tail independently passed in Python 3.12.16.
- All four disjoint consecutive argument batches exited 0: 0–4 (5 indices), 5–8 (4), 9–15 (7), and 16–29 (14). Native start around 06:00:55 UTC on 2026-12-21; final batch finished by the 06:17–06:18 UTC poll. Each native invocation demands a complete successful closed outer box and never returns success after a stopped branch.
- Total observed outer recursion visits: **10,169,124**.

~~~text
PASS 0 7835841
PASS 1 1214603
PASS 2 420369
PASS 3 154563
PASS 4 110851
PASS 5 87955
PASS 6 95607
PASS 7 94175
PASS 8 87363
PASS 9 42921
PASS 10 12289
PASS 11 4777
PASS 12 1979
PASS 13 1259
PASS 14 1057
PASS 15 967
PASS 16 467
PASS 17 435
PASS 18 409
PASS 19 295
PASS 20 269
PASS 21 121
PASS 22 103
PASS 23 103
PASS 24 95
PASS 25 91
PASS 26 43
PASS 27 39
PASS 28 39
PASS 29 39
~~~

A transcript-only check verifies exact identities, distinct coverage and the sum, not arithmetic signs. For a new proof replay compile the same C++ and run all indices 0 through 29, waiting for every native invocation and comparing the output. The fixed-cap positive debit in the inherited multi-inactive case still uses strictly smaller **actual** attained odds, obtained from the published exact rational witness.
