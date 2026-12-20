"""T2: Verify telescoping identity 1 - S_raw = B_8 - K*L_8 at the k=8 witness.
Pure stdlib fractions.Fraction, zero floats.
"""
from fractions import Fraction as F
from itertools import combinations

# k=8 witness parameters
A_NUM = [4760681, 5984306, 6920037, 7606151, 8134557, 8576518, 8980633]
DENOM = 100000000
S_NUM = 8332005

a = [F(n, DENOM) for n in A_NUM]
s = F(S_NUM, DENOM)
x = 1 - s
m = 7

P = [F(1)]
for i in range(m):
    P.append(P[-1] * (1 - a[i]))
q = P[m]
rho = [a[j] / (1 - a[j]) for j in range(m)]

# Seller costs and masses
c = [F(0)] + [1 - P[i] * x for i in range(1, m + 1)]
f = [q] + [q * a[i] / P[i + 1] for i in range(m)]

# Seller mean
M = sum(f[i] * c[i] for i in range(m + 1))
d = M / q

# Build T_8 words
def build_words(k):
    words = [(), (1,)]
    for i1 in range(2, k):
        pool = list(range(1, i1 - 1))
        for r in range(0, len(pool) + 1):
            for combo in combinations(pool, r):
                words.append((i1,) + tuple(sorted(combo, reverse=True)))
    return words

words = build_words(8)

# Compute h_w, v_w, b_w, g_{u,j}, w_w
def compute_h(word):
    if not word:
        return F(0)
    r = len(word)
    h = F(0)
    for t in range(r):
        i_t = word[t]
        term = P[i_t - 1]
        for u in range(t + 1, r):
            term *= rho[word[u] - 1]
        h += ((-1) ** (r - 1 - t)) * term
    return h

# p_i = sum_{j<=i} a_j
p = [F(0)]
for i in range(m):
    p.append(p[-1] + a[i])
A = p[m]

node_data = {}
for w in words:
    h_w = compute_h(w)
    v_w = 1 - h_w * x
    if w == ():
        b_w = None  # root
        E_w = None
    else:
        ell = w[-1]  # last letter, 1-indexed
        b_w = 1 + p[ell - 1] - h_w / P[ell - 1]
        E_w = q * (s + x * b_w)
    node_data[w] = {'h': h_w, 'v': v_w, 'b': b_w, 'E': E_w}

# Compute edge gains g_{u,j} and weights w_w
# g_{u,j} = a_j * (1 - h_u / P_j)
# w_w = w_parent * f_{i_r} * (v_parent - c_{i_r}) / E(v_w)
weights = {(): F(1)}
# Process in order of increasing depth
sorted_words = sorted(words, key=lambda w: (len(w), w))
for w in sorted_words:
    if w == ():
        continue
    parent = w[:-1]
    j = w[-1]  # last letter, 1-indexed cost rank
    h_parent = node_data[parent]['h']
    v_parent = node_data[parent]['v']
    E_w = node_data[w]['E']
    # f_j * (v_parent - c_j)
    gain = f[j] * (v_parent - c[j])
    weights[w] = weights[parent] * gain / E_w

# Compute L_8 = sum_{w != ()} w_w * E(v_w)
L8 = sum(weights[w] * node_data[w]['E'] for w in words if w != ())

# Compute B_8 = 1 + M * sum_{w != ()} w_w
B8 = 1 + M * sum(weights[w] for w in words if w != ())

# Compute S_raw at K = B_8/L_8 (the witness K)
K = B8 / L8

# Raw recursion n_raw on [s, c_{m}]
# On [s, c_1]: n_raw(v) = K - d/v
# On [c_{i-1}, c_i]: n_raw(v) = K + (sum_{j<i} f_j*(v-c_j)*n_raw(t_j(v)) - M) / E(v)
# where t_j(v) = c_j - rho_j*(v-c_j)

def t_j(v, j):
    """Missed-cost cutoff for cost c_j at value v."""
    return c[j] - rho[j - 1] * (v - c[j])

def E_of(v):
    """First-best gain E(v) = sum f_l * (v - c_l)^+"""
    return sum(f[l] * max(F(0), v - c[l]) for l in range(m + 1))

# Compute n_raw at each U_i = 1 - P_{i-1}*x
# U_1 = s, U_i = c_{i-1} for i>=2
U = [1 - P[i - 1] * x for i in range(1, m + 1)]

# We need n_raw at all tree node values (they are the t_j cutoffs)
# Build memo table
n_raw_memo = {}

def n_raw(v):
    if v in n_raw_memo:
        return n_raw_memo[v]
    # Find which interval [c_{i-1}, c_i] contains v
    if v <= c[1]:
        result = K - d / v
    else:
        # Find i such that c_{i-1} < v <= c_i
        for i in range(2, m + 1):
            if c[i - 1] < v <= c[i]:
                num = -M
                for j in range(1, i):
                    if c[j] < v:
                        tj = t_j(v, j)
                        num += f[j] * (v - c[j]) * n_raw(tj)
                result = K + num / E_of(v)
                break
        else:
            raise ValueError(f"v={v} not in any interval")
    n_raw_memo[v] = result
    return result

# S_raw = sum_{i=1}^m f_i * (1 - c_i) * n_raw(U_i)
S_raw = sum(f[i] * (1 - c[i]) * n_raw(U[i - 1]) for i in range(1, m + 1))

# Verify telescoping: 1 - S_raw = B_8 - K * L_8
lhs = 1 - S_raw
rhs = B8 - K * L8

print(f"K = B_8/L_8 = {float(K):.15f}")
print(f"1 - S_raw = {float(lhs):.15e}")
print(f"B_8 - K*L_8 = {float(rhs):.15e}")
assert lhs == rhs, f"Telescoping mismatch: {lhs} != {rhs}"
print(f"Exact equality: 1 - S_raw = B_8 - K*L_8 = {lhs}")
print("T2 PASS: telescoping identity verified exactly")
