"""Replay the witness caps and exact scalar comparisons for live-count transfer."""

import sys
from fractions import Fraction as Q
from pathlib import Path

if not __debug__:
    raise RuntimeError("Assertions required")

unified_k = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(unified_k / path) for path in ("wave3/teamB_localization", "breaker")]
from verify_chord import witness
from verify_cubic_chord import profile
from verify_witnesses_k8_9_10 import main as replay_small_witnesses

OLD_CAP = Q(454362, 100000)
LIMIT_ETA = Q(46, 125)

# The first two caps come from the exact primal witness replays.
# All subsequent caps are established by the chord checker.
BANDS = (
    (9, 9, Q("4.48146"), 4),
    (10, 11, Q("4.433"), 4),
    (12, 13, Q("4.4"), 4),
    (14, 15, Q("4.335"), 4),
    (16, 16, Q("4.293"), 5),
    (17, 19, Q("4.277"), 5),
    (20, 23, Q("4.236"), 5),
    (24, None, Q("4.2"), 5),
)


def eta(inactive):
    return Q(inactive, inactive + 1) ** (inactive + 1)


def check_transfers():
    # The degree-six sum is smaller than e. Its reciprocal is below LIMIT_ETA.
    factorial = 1
    partial_exp = Q(1)
    for degree in range(1, 7):
        factorial *= degree
        partial_exp += Q(1, factorial)
    assert partial_exp * LIMIT_ETA > 1

    expected_start = 9
    for start, end, cap, maximum_live in BANDS:
        assert start == expected_start
        assert 4 < cap < OLD_CAP < Q(91, 20)
        credit_factor = (131 * cap - 69) / (131 * cap + 131)
        margin = cap
        for live in range(1, maximum_live + 1):
            assert start - 1 - live >= 7 - live >= 1
            old_eta = eta(7 - live)
            high_eta = LIMIT_ETA if end is None else eta(end - 1 - live)
            cap_gap = OLD_CAP - cap
            linear_change = high_eta * cap - old_eta * OLD_CAP
            square_change = high_eta * cap**2 - old_eta * OLD_CAP**2
            if linear_change < 0:
                margin = min(margin, cap_gap)
            else:
                residual = cap_gap - credit_factor * max(0, square_change)
                assert residual > 0, (start, end, live, residual)
                margin = min(margin, residual)
        print(f"PASS {start}–{end if end is not None else '∞'} r≤{maximum_live}"
              f" bracket margin >= {margin * 10**6 // 1}/10^6")
        if end is not None:
            expected_start = end + 1
    assert BANDS[-1][1] is None


def main():
    replay_small_witnesses()
    # Pinned endpoints of those two witness enclosures.
    import json

    data_path = unified_k / "breaker/witnesses_k8_9_10.json"
    witnesses = json.loads(data_path.read_text())["exact_verified_witnesses"]
    for k, _, cap, _ in BANDS[:2]:
        assert Q(witnesses[str(min(k, 10))]["K_upper_hi_str"]) < cap
    for start, _, cap, _ in BANDS[2:]:
        witness(start - 1, cap, x=Q(93565, 100000), profile=profile)
    check_transfers()


if __name__ == "__main__":
    main()
