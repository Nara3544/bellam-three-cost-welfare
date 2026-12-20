"""Independent primal evaluation of the A2 rational center."""
import sys
from pathlib import Path
from fractions import Fraction as Q
from a2_hessian import CENTER, ratio
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from verify_unified import Seller, diagonal_tree_eval, audit_primal_all_reserves

if not __debug__:
    raise RuntimeError('assertions required')
a, x = list(CENTER[:-1]), CENTER[-1]
info = diagonal_tree_eval(a, 1-x)
sel = Seller(a, [x]*7)
pairs = sorted((info['v'][w], info['w'][w]/info['Z_k']) for w in info['words'])
v, p = map(list, zip(*pairs))
assert len(set(v)) == 65 and min(p)>0 and sum(p)==1
cuts, probes, value = audit_primal_all_reserves(sel.c, sel.f, sel.F, v, p, info['tau'])
assert value == info['tau'] == ratio(a, x)
lo = 81961228086382037407669502622480287291477010395496
assert lo < value*10**50 < lo+1
assert (cuts, probes)==(67,134)
print('PASS center',len(v),cuts,probes,lo,lo+1)
