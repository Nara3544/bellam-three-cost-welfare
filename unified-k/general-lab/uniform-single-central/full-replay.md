# Central full directed replay: 10-11 cost band

## Result

**UNRESOLVED. No new coverage result is claimed.** The requested complete run did not print `PASS`; it stopped at the width guard and returned a nonzero exit.

| Item | Recorded value |
|---|---|
| Working directory | `/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/general-lab/uniform-single-central` |
| Command | `python3 -B -u replay_optimized.py --full` |
| Raw driver process exit | `1` |
| Checker exit reported by the driver | `1` (`subprocess.CalledProcessError`) |
| Checker stop | `UNRESOLVED nodes=128534653 split=3 scaled_width=9.4622373580932617e-07` |
| PASS line | None |

The earlier `--leaf` result (`PASS 1`) concerns the previously logged box only. It does not establish coverage for the original central domain, and the full run above did not pass.

The driver compiled the temporary checker with `-std=c++17 -O3 -ffp-contract=off -fno-fast-math -DDIRECTED_REPLAY`. In `--full` mode it retains the original central domain and makes only the lambda-cap replacement described below.

## Exact source and replay hashes

SHA-256 was computed before and after the run; the values were identical. The optimized-source hash is for the exact UTF-8 source string passed to `clang++` after the driver's single replacement, not for a file written into the source tree.

| Role | File or stream | SHA-256 |
|---|---|---|
| Replay driver | [replay_optimized.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/general-lab/uniform-single-central/replay_optimized.py) | `b11efab1791b46d55cdf98c93fede50d0b9420677ce726629032e710e0afcabb` |
| C++ source read by the driver | [verify_weighted.cpp](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/general-lab/uniform-single-replay/verify_weighted.cpp) | `ff301b0704e8c3697e0f5b3c8a548ebd5a4bc29853edfad176ddd5df5f9b36bc` |
| Optimized in-memory source stream | `I(a.l)/(N-1)` replaced once by `9*I(a.l)/(10*(N-1))` | `d0268b2c72ced52904ee6a2db6ab2f7701a6b8bd4ef8a3ebb2e1a884321e4043` |

No source file was edited during the replay or the subsequent diagnostic. No git operation or delegation was used.

## Complete captured stop output

The following is the complete combined terminal output returned by the background process (Markdown line endings are normalized to LF):

```text
UNRESOLVED nodes=128534653 split=3 scaled_width=9.4622373580932617e-07
x0=[0.37428310513496399,0.3742833137512207] hex=[0x1.7f4412p-2,0x1.7f442p-2]
x1=[0.035026531666517258,0.035026589408516884] hex=[0x1.1eeff6p-5,0x1.1ef015p-5]
x2=[0.022786490619182587,0.022786553949117661] hex=[0x1.755578p-6,0x1.7555bcp-6]
x3=[1.9533885419368744,1.9533923268318176] hex=[0x1.f411458p+0,0x1.f41185p+0]
x4=[1.2871856689453125,1.2872314453125] hex=[0x1.4985p+0,0x1.4988p+0]
Traceback (most recent call last):
  File "/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/general-lab/uniform-single-central/replay_optimized.py", line 46, in <module>
    main()
  File "/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/general-lab/uniform-single-central/replay_optimized.py", line 42, in main
    subprocess.run([binary], check=True)
  File "/Library/Developer/CommandLineTools/Library/Frameworks/Python3.framework/Versions/3.9/lib/python3.9/subprocess.py", line 528, in run
    raise CalledProcessError(retcode, process.args,
subprocess.CalledProcessError: Command '[PosixPath('/var/folders/y5/cqt59v5j6jv49h00h4vn5gsr0000gn/T/bellam-tie-bonus-42y5xe7s/checker')]' returned non-zero exit status 1.
```

## Exact unresolved box retained

The split coordinate is index 3 (`H`), with scaled width `9.4622373580932617e-07`. The exact binary64 endpoints are:

```text
x0 (t)  = [0.37428310513496399,0.3742833137512207]
          hex=[0x1.7f4412p-2,0x1.7f442p-2]
x1 (c)  = [0.035026531666517258,0.035026589408516884]
          hex=[0x1.1eeff6p-5,0x1.1ef015p-5]
x2 (u)  = [0.022786490619182587,0.022786553949117661]
          hex=[0x1.755578p-6,0x1.7555bcp-6]
x3 (H)  = [1.9533885419368744,1.9533923268318176]
          hex=[0x1.f411458p+0,0x1.f41185p+0]
x4 (yy) = [1.2871856689453125,1.2872314453125]
          hex=[0x1.4985p+0,0x1.4988p+0]
```

This is a stopping box from the full directed search, not a witnessed feasible point and not a passed cover.

## Bonus-cap analysis at the stopping box

A temporary diagnostic copy was generated in memory from the same source and optimized replacement, compiled with the same directed flags, and given the exact hexadecimal endpoints above. It added diagnostic prints and called `test` once at the root; it did not modify the repository source and was not a coverage run. The diagnostic returned `ROOT_REJECTED=0`.

The interval evaluations show that the a-based cap is the binding minimum in every one of the six iterations, for both the old and optimized lambda formulas. Neither the constant cap `1` nor the shift-based cap binds.

| Iteration | Old cap `a/(N-1)` | Optimized cap `9a/(10(N-1))` | Shift cap `shift^2/(R(1+R))` | Observed lambda |
|---|---|---|---|---|
| 0-4 | `[0x1.704aeca5b2a28p-5,0x1.704aeca5b2a2fp-5]` | `[0x1.4b76a1c853f88p-5,0x1.4b76a1c853f91p-5]` | `[0x1.8367263500246p-2,0x1.836754c48ff1ap-2]` | Old lambda equals old cap; new lambda equals new cap, componentwise |
| 5 | `[0x1.704af6b54c9acp-5,0x1.704af6b54c9b3p-5]` | `[0x1.4b76aad65e8b2p-5,0x1.4b76aad65e8bcp-5]` | `[0x1.8365025c50ba8p-2,0x1.836530eb9eafap-2]` | Old lambda equals old cap; new lambda equals new cap, componentwise |

In decimal, the old cap is approximately `0.04495760`-`0.04495762`, the optimized cap is approximately `0.04046184`-`0.04046186`, and the shift cap is approximately `0.378315`-`0.378324`. The optimized cap is the unconstrained maximizer of the bonus quadratic, so the old cap's suboptimality is not the remaining obstruction at this directed root.

The optimized bonus does increase the bound. At iteration 0, its lower endpoint rises from `0x1.1628e8687470bp-5` (`0.033955053255011768`) to `0x1.19a304e9c2b22p-5` (`0.034379491420699418`). Nevertheless, at iteration 5 the directed intervals are:

```text
H           = [0x1.f411458p+0,0x1.f41185p+0]
H_bound_opt = [0x1.f411841bac55dp+0,0x1.f411a351a90b8p+0]
H.hi - H_bound_opt.lo = 5.316147944078864e-08 > 0
```

Therefore the rejection comparison `H.h < H_bound.l` still does not fire at the root. The bonus cap binds, but the optimized bonus alone does not reject this entire interval box. This local diagnostic does not prove that every point survives, does not establish a feasible point, and does not change the unresolved full-run result.

## Follow-up on this exact box

With the optimized bonus, the same directed checker passes the five
hexadecimal intervals above in three recursive visits when its width
guard is changed from `1e-6` to `1e-10`. The sole split is the
selected H coordinate. This confirms that the recorded box is
excludable by subdivision. The result covers this box only.
