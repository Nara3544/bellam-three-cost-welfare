"""Exact regression for INTERMEDIATE.md (run Python 3.12 -B, assertions on, no floats).

Part A verifies at the k=8,9,10 rational witnesses (both stored K bracket ends):
  (A1) switch identity      vals[j] == dS/dR_{j-1} + (1-a_j) dS/da_j   (verify_switch.py)
  (A2) suffix identity      dS/dR_{j-1} == q x S_j,  S_j = sum_{i=j}^m a_i J_i
  (A3) s identity           dS/ds == -q S_1
  (A4) combined             vals[j] == q x S_j + (1-a_j) dS/da_j
  (A5) adjacent differences vals[j]-vals[j+1] == q x u_j + diff_j - diff_{j+1}
       (u_j = a_j J_j, diff_j = (1-a_j) dS/da_j; T_{m+1} := 0)
  (A6) witness evidence: u has at most one strict sign change, never + before -,
       is nondecreasing (discrete concavity of the switch sequence), u_1 < 0 < u_m,
       every suffix sum S_j > 0 (j=2..m) and every switch vals[j] > 0 (j=2..m).

Part B tests the variation-diminishing reduction lemma of INTERMEDIATE.md on
exact rational sequences: under S_1 = 0, at most one strict sign change, and
u_m > 0, every suffix sum S_j (j=2..m) is >= 0 and S_j > 0 for all j beyond the
first strict negative; if u_1 < 0 then all S_j > 0.  Also documents that the
one-change hypothesis is sufficient but not necessary, and cannot be dropped.
"""
from verify_switch import Q, ROOT, Seller, json, eval_raw_ordered, sources, differentiate


def suffix_sums(u):
    """S[j] = sum_{i=j}^m u_i for j = 1..m+1 (1-indexed; S[0] unused, S[m+1] = 0)."""
    m = len(u)
    S = [Q(0)] * (m + 2)
    for j in range(m, 0, -1):
        S[j] = S[j + 1] + u[j - 1]
    return S


def strict_signs(u):
    return [1 if t > 0 else -1 for t in u if t != 0]


def one_change_at_most(u):
    sg = strict_signs(u)
    return sum(1 for p, c in zip(sg, sg[1:]) if p != c) <= 1


def no_plus_before_minus(u):
    seen = False
    for t in u:
        if t > 0:
            seen = True
        elif t < 0 and seen:
            return False
    return True


def reduction(u):
    """Telescoping reduction.  Hypotheses (asserted): S_1 = 0, at most one strict
    sign change, u_m > 0.  Derives: the change is exactly one, from - to +;
    every S_j (j = 2..m) is >= 0; S_j > 0 for all j > p where p is the first
    strict negative index (p <= m-1); if u_1 < 0 then all S_j > 0 (j = 2..m).
    Returns p."""
    m = len(u)
    S = suffix_sums(u)
    assert S[1] == 0, 's-stationarity fails'
    assert one_change_at_most(u), 'variation-diminishing hypothesis (U) fails'
    assert u[-1] > 0, 'last switch positivity (LAST_SIGN.md) fails'
    sg = strict_signs(u)
    assert sg[-1] == 1, 'u_m > 0 forces the last strict sign to be +'
    changes = sum(1 for p, c in zip(sg, sg[1:]) if p != c)
    assert changes == 1, 'sum=0 with u_m>0 excludes zero changes'
    assert sg == sorted(sg), 'the single change must be from - to +'
    assert no_plus_before_minus(u)
    neg = [i for i, t in enumerate(u, 1) if t < 0]
    assert neg, 'sum=0 and u_m>0 force a strict negative'
    p = neg[0]
    assert p <= m - 1, 'u_m > 0 forces p <= m-1'
    istar = next(j for j in range(1, m + 1) if all(t >= 0 for t in u[j - 1:]))
    assert all(t <= 0 for t in u[:istar - 1]), 'prefix before the crossing is <= 0'
    for j in range(2, m + 1):
        assert S[j] >= 0
        if j >= istar:
            assert S[j] >= u[-1] > 0, 'suffix of nonnegatives including u_m'
        else:
            assert S[j] == -sum(u[:j - 1]), 'telescoping against S_1 = 0'
        assert (S[j] > 0) == (j > p), 'strict exactly beyond the first negative'
    if u[0] < 0:
        assert p == 1 and all(S[j] > 0 for j in range(2, m + 1))
    return p


def part_a():
    data = json.loads((ROOT / 'breaker/witnesses_k8_9_10.json').read_text(),
                      parse_float=str)['exact_verified_witnesses']
    for k in (8, 9, 10):
        row = data[str(k)]
        a = list(map(Q, row['a_str']))
        x = Q(row['x_str'])
        m = k - 1
        s = Seller(a, [x] * (k - 1))
        for key in ('K_upper_lo_str', 'K_upper_hi_str'):
            K = Q(row[key])
            _S, J, _swj, dS_dR, dS_ds, _mono = eval_raw_ordered(s, K)
            vals = sources(s, K)
            diff = {j: differentiate(s, K, j) for j in range(2, k)}
            u = [a[i] * J[i] for i in range(m)]          # u_i = a_i J_i, i = 1..m
            S = suffix_sums(u)
            qx = s.q * x
            for j in range(2, k):
                assert vals[j] == dS_dR[j - 2] + diff[j]           # (A1)
                assert dS_dR[j - 2] == qx * S[j]                   # (A2)
                assert vals[j] == qx * S[j] + diff[j]               # (A4)
            assert dS_ds == -s.q * S[1]                             # (A3)
            for j in range(2, k - 1):                              # (A5)
                assert vals[j] - vals[j + 1] == qx * u[j - 1] + diff[j] - diff[j + 1]
            assert vals[m] == qx * u[m - 1] + diff[m]               # (A5) at j = m
            # (A6) witness evidence
            assert one_change_at_most(u) and no_plus_before_minus(u)
            assert all(u[i] <= u[i + 1] for i in range(m - 1)), 'u not nondecreasing'
            assert u[0] < 0 < u[-1]
            assert all(S[j] > 0 for j in range(2, m + 1))
            assert all(vals[j] > 0 for j in range(2, k))
            pat = ''.join('+' if t > 0 else ('-' if t < 0 else '0') for t in u)
            print(f'k={k} {key}: u signs {pat}  nondecreasing  '
                  f'min switch {min(vals[j] for j in range(2, k)) * 10**6 // 1}e-6  PASS')


def part_b():
    # zero-run degradation: first switch exactly zero when u_1 = 0
    assert reduction([Q(0), Q(-1), Q(1)]) == 2
    S = suffix_sums([Q(0), Q(-1), Q(1)])
    assert S[2] == 0 and S[3] > 0
    assert reduction([Q(0), Q(0), Q(-1), Q(1)]) == 3
    S = suffix_sums([Q(0), Q(0), Q(-1), Q(1)])
    assert S[2] == 0 and S[3] == 0 and S[4] > 0
    # strict everywhere when u_1 < 0
    assert reduction([Q(-2), Q(-1), Q(0), Q(3)]) == 1
    # (U) cannot be dropped: sum=0, u_m>0, two changes, negative suffix sum
    bad = [Q(1), Q(-2), Q(1)]
    assert not one_change_at_most(bad) and suffix_sums(bad)[2] < 0
    # (U) is sufficient, not necessary: two changes yet all interior sums > 0
    ok = [Q(-2), Q(1), Q(-2), Q(3)]
    assert not one_change_at_most(ok)
    S = suffix_sums(ok)
    assert all(S[j] > 0 for j in range(2, 5))
    # fuzz: random u with sum forced to 0 and u_m > 0 (retry until u_m > 0)
    import random
    rng = random.Random(20261219)
    sat = vio = vio_neg = 0
    tried = 0
    while tried < 3000:
        m = rng.randint(3, 9)
        u = [Q(rng.randint(-40, 40), rng.randint(1, 7)) for _ in range(m - 1)]
        last = -sum(u)
        if last <= 0:
            continue
        u.append(last)
        tried += 1
        assert suffix_sums(u)[1] == 0 and u[-1] > 0
        S2 = suffix_sums(u)
        if one_change_at_most(u):
            sat += 1
            p = reduction(u)
            assert all(S2[j] >= 0 for j in range(2, m + 1))
            assert all((S2[j] > 0) == (j > p) for j in range(2, m + 1))
        else:
            vio += 1
            if any(S2[j] < 0 for j in range(2, m + 1)):
                vio_neg += 1
    print(f'fuzz: {sat} satisfy (U) (reduction verified), {vio} violate (U), '
          f'{vio_neg} of those have a negative suffix sum')
    print('PASS part B')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    part_a()
    part_b()
    print('PASS: intermediate switch identities and reduction lemma')
