"""Scan K values to find the maximum provable lower bound for m=7."""
import sys
from a1_diagonal_lower import build_diagonal, exact_tensor, proof, P
import numpy as np

k_list = [(int(x.split('/')[0]), int(x.split('/')[1])) for x in sys.argv[1:]]
if not k_list:
    k_list = [(439,100),(440,100),(441,100),(442,100),(443,100),(444,100),(445,100)]

for k_prime, t in k_list:
    K = k_prime / t
    P.n = 8
    F = build_diagonal(7, k_prime, t)
    B = exact_tensor(F)
    neg = np.count_nonzero(B < 0)
    print(f"K={K:.4f} ({k_prime}/{t}): neg={neg}", end=" ", flush=True)
    try:
        leaves, depth = proof(B, 0, 80)
        print(f"PASS leaves={leaves} depth={depth}", flush=True)
    except ArithmeticError as e:
        print(f"FAIL: {e}", flush=True)
