"""T1: Verify |T_8| = 65 and strict distinctness of buyer values at the k=8 witness.
Pure stdlib fractions.Fraction, zero floats.
"""
from fractions import Fraction as F
from itertools import product

# k=8 witness parameters (from breaker/witnesses_k8_9_10.json)
A_NUM = [4760681, 5984306, 6920037, 7606151, 8134557, 8576518, 8980633]
DENOM = 100000000
S_NUM = 8332005

a = [F(n, DENOM) for n in A_NUM]
s = F(S_NUM, DENOM)
x = 1 - s
m = 7  # positive costs

# P_i = prod_{j<=i} (1-a_j)
P = [F(1)]
for i in range(m):
    P.append(P[-1] * (1 - a[i]))
q = P[m]

# rho_j = a_j / (1-a_j)
rho = [a[j] / (1 - a[j]) for j in range(m)]

# Build T_8 word set
# T_k = {()} | {(1)} | {(i_1,...,i_r) : r>=1, 2<=i_1<=k-1, i_1-2>=i_2>i_3>...>i_r>=1}
def build_words(k):
    words = [()]
    words.append((1,))
    for i1 in range(2, k):
        # subsets of {1,...,i1-2} in strictly decreasing order
        pool = list(range(1, i1 - 1))  # {1,...,i1-2}
        for r in range(0, len(pool) + 1):
            from itertools import combinations
            for combo in combinations(pool, r):
                word = (i1,) + tuple(sorted(combo, reverse=True))
                words.append(word)
    return words

words = build_words(8)
print(f"|T_8| = {len(words)} (expected 65)")
assert len(words) == 65, f"Expected 65 words, got {len(words)}"

# Compute h_w for each word: h_w = sum_{t=1}^r (-1)^{r-t} P_{i_t-1} prod_{u=t+1}^r rho_{i_u}
def compute_h(word):
    if not word:
        return F(0)
    r = len(word)
    h = F(0)
    for t in range(r):
        i_t = word[t]  # 1-indexed cost rank
        # P_{i_t - 1}
        term = P[i_t - 1]
        # prod_{u=t+1}^r rho_{i_u}
        for u in range(t + 1, r):
            i_u = word[u]
            term *= rho[i_u - 1]  # rho is 0-indexed
        sign = (-1) ** (r - 1 - t)
        h += sign * term
    return h

# Compute v_w = 1 - h_w * x
values = {}
for w in words:
    h_w = compute_h(w)
    v_w = 1 - h_w * x
    values[w] = v_w

# Check strict distinctness
val_list = list(values.values())
assert len(val_list) == len(set(val_list)), "Duplicate values found!"
print(f"All {len(val_list)} buyer values are strictly distinct: PASS")

# Verify interval localization: depth-1 nodes
# v_{(1)} = U_1 = s, v_{(i)} = U_i = c_{i-1} for 2<=i<=k-1
c = [F(0)] + [1 - P[i] * x for i in range(1, m + 1)]
U = [1 - P[i - 1] * x for i in range(1, m + 1)]

v1 = values[(1,)]
assert v1 == s, f"v_(1) = {v1} != s = {s}"
print(f"v_(1) = s = {float(s):.10f}: PASS")

for i in range(2, 8):
    vi = values[(i,)]
    expected = U[i - 1]  # U_i = 1 - P_{i-1} x
    assert vi == expected, f"v_({i}) = {vi} != U_{i} = {expected}"
print(f"v_(i) = U_i for i=2..7: PASS")

# Verify nonroot nodes lie in [s, U_7]
U7 = U[6]  # U_7 = 1 - P_6 * x
for w in words:
    if w == ():
        continue
    v = values[w]
    assert s <= v <= U7, f"v_{w} = {v} not in [{s}, {U7}]"
print(f"All nonroot values in [s, U_7]: PASS")

print("T1 PASS: |T_8|=65, strict distinctness, interval localization")
