"""Independently replay the rational box cover for activated equal-profit staircases."""
from fractions import Fraction as Q

def replay(m, odds, threshold):
    splits = safe = infeasible = depth_max = 0
    def visit(box, depth):
        nonlocal splits, safe, infeasible, depth_max
        depth_max = max(depth_max, depth)
        (AL, AH), (aL, aH), (uL, uH) = box
        pL = aL + uL
        if pL >= AH or aH <= 0 or aL >= 1:
            infeasible += 1
            return
        ac = min(max(AL/m, aL), aH)
        survival = (1-ac) * (1-max(Q(0), AL-ac)/(m-1))**(m-1)
        inv = 1/survival
        if inv >= odds+1:
            infeasible += 1
            return
        L = (inv-1-AH)/(odds+1-inv)
        if L > 0:
            offset = max(uL, (1+aH)*pL-aH*AH)
            D = L + offset
            J = max(Q(0), (AH**2-aL**2-max(Q(0), AL-aH)**2/(m-1))/2)
            numerator = (L+AH)*aH*J*(L+uH*D)
            denominator = L*D**2
            if numerator < threshold*denominator:
                safe += 1
                return
        if depth >= 60:
            raise ArithmeticError(f"Uncovered box: {box}")
        axis = max(range(3), key=lambda d: ((box[d][1]-box[d][0])*(2 if d == 1 else 1), d))
        lo, hi = box[axis]
        mid = (lo+hi)/2
        lower, upper = list(box), list(box)
        lower[axis], upper[axis] = (lo, mid), (mid, hi)
        splits += 1
        visit(lower, depth+1)
        visit(upper, depth+1)
    visit(((Q(1,5),Q(2)),(Q(0),Q(1)),(Q(0),Q(2))),0)
    if splits+1 != safe+infeasible:
        raise ArithmeticError("Incomplete cover")
    print(f"PASS independent cover: k<={m+1}, K<={odds}: {2*splits+1} nodes, {safe} strict, {infeasible} infeasible, depth {depth_max}", flush=True)

if __name__ == "__main__":
    replay(7, Q(24,5), Q(99,100))
    replay(11, Q(204903,45097), Q(99,100))
    replay(7, Q(249,50), Q(9999,10000))
