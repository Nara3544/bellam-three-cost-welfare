from fractions import Fraction as Q
from itertools import product


def suffix_maxima(Y):
    return [max(Y[i:]) for i in range(len(Y))]


def strict_splits(Y):
    """Return mathematical one-based split indices j."""
    return [j for j in range(2, len(Y) + 1)
            if Y[j - 2] > max(Y[j - 1:])]


def record_blocks(Y):
    """TERMINAL_GLOBAL blocks, returned with one-based endpoints."""
    result = []
    start = 0
    while start < len(Y):
        level = max(Y[start:])
        end = next(i for i in range(start, len(Y)) if Y[i] == level)
        result.append((start + 1, end + 1))
        start = end + 1
    return result


def completed_profile(Y):
    blocks = record_blocks(Y)
    nonsingleton = next(((p, r) for p, r in blocks if r > p), None)
    if nonsingleton is None:
        return None
    p, r = nonsingleton
    y = suffix_maxima(Y)[p - 1]
    return p, r, y, Y[:p - 1] + (y,) * (len(Y) - p + 1)


def check_combinatorial_profile(Y):
    m = len(Y)
    Z = suffix_maxima(Y)
    splits = strict_splits(Y)
    for j in range(2, m + 1):
        assert (Y[j - 2] > max(Y[j - 1:])) == (Z[j - 2] > Z[j - 1])
    if splits:
        j_star = splits[-1]
        assert all(Z[i - 1] == Y[-1] for i in range(j_star, m + 1))

    completed = completed_profile(Y)
    if completed is None:
        return
    p, r, y, C = completed
    assert all(Y[i - 1] == Z[i - 1] for i in range(1, p))
    assert all(C[i] >= C[i + 1] for i in range(m - 1))
    above = {i + 1 for i in range(m) if C[i] > y}
    if splits:
        j_star = splits[-1]
        assert all(i < p and i < j_star for i in above)
    else:
        assert not above
    # TERMINAL_GLOBAL's final tie is a hypothesis of this enumeration.
    assert Y[-2] == Y[-1]
    assert r < m


def seller_data(Y, a):
    m = len(Y)
    P = [Q(1)]
    for a_i in a:
        P.append(P[-1] * (1 - a_i))
    q = P[-1]
    f = [q] + [q * a[i] / P[i + 1] for i in range(m)]
    c = [Q(0)] + [1 - P[i + 1] * Y[i] for i in range(m)]
    return P, q, f, c


def mean(f, c):
    return sum(f[i] * c[i] for i in range(1, len(c)))


def check_feasible_example(Y, a, expected, strict_mean):
    m = len(Y)
    P, q, f, c = seller_data(Y, a)
    assert all(0 < c[i] < 1 for i in range(1, m + 1))
    assert all(c[i] < c[i + 1] for i in range(m))
    assert Y[0] == max(Y) and Y[0] < 1 and Y[-2] == Y[-1]

    p, r, y, C = completed_profile(Y)
    j_star = strict_splits(Y)[-1]
    assert (p, r, j_star, y) == expected
    assert all(C[i] >= C[i + 1] for i in range(m - 1))

    repaired = c[:]
    for i in range(p, r + 1):
        repaired[i] = 1 - P[i] * y
    completed = repaired[:]
    for i in range(r + 1, m + 1):
        completed[i] = 1 - P[i] * y

    assert repaired[r] == c[r]
    assert all(repaired[i] > c[r] for i in range(r + 1, m + 1))
    assert all(completed[i] > c[r] for i in range(r + 1, m + 1))
    assert all(completed[i] <= repaired[i] for i in range(r + 1, m + 1))
    means = (mean(f, completed), mean(f, repaired), mean(f, c))
    if strict_mean:
        assert means[0] < means[1] < means[2]
    else:
        assert means[0] <= means[1] <= means[2]

    U_m = 1 - P[m - 1] * Y[m - 1]
    assert U_m == c[m - 1]
    assert r <= m - 1 and c[r] <= U_m
    return p, r, j_star, y, C, U_m, means


def main():
    count = 0
    for m in range(2, 7):
        for values in product(range(1, 5), repeat=m):
            Y = tuple(Q(v) for v in values)
            if Y[0] != max(Y) or Y[-2] != Y[-1]:
                continue
            check_combinatorial_profile(Y)
            count += 1
    print("exact combinatorial profiles:", count)

    # p > j*, tied singleton ranks before the block, and Y_{j*} = y.
    Y1 = (Q(4, 5), Q(3, 5), Q(3, 5), Q(2, 5), Q(3, 5), Q(3, 5))
    a1 = (Q(1, 10), Q(1, 5), Q(1, 7), Q(1, 9), Q(1, 2), Q(1, 11))
    p, r, j_star, y, C, U_m, means = check_feasible_example(
        Y1, a1, (4, 5, 2, Q(3, 5)), strict_mean=False)
    assert Y1[j_star - 1] == y and Y1[1] == Y1[2] == y
    assert [i + 1 for i in range(len(Y1)) if C[i] > y] == [1]
    print("tie/O1 example: blocks", record_blocks(Y1),
          "j*", j_star, "block", (p, r), "Y_j* = y =", y)
    print("tie/O1 example: U_m = c_(m-1) =", U_m,
          "means =", means)

    # Later actual holes give strict completed < repaired < original means.
    Y2 = (Q(5, 6), Q(2, 3), Q(1, 3), Q(1, 2), Q(1, 6), Q(1, 6))
    a2 = (Q(1, 10), Q(1, 5), Q(1, 7), Q(1, 2), Q(1, 8), Q(1, 11))
    p, r, j_star, y, C, U_m, means = check_feasible_example(
        Y2, a2, (3, 4, 5, Q(1, 2)), strict_mean=True)
    print("strict-mean example: blocks", record_blocks(Y2),
          "j*", j_star, "block", (p, r), "y =", y)
    print("strict-mean example: means =", means)
    print("ALL EXACT CHECKS PASS")


if __name__ == "__main__":
    main()
