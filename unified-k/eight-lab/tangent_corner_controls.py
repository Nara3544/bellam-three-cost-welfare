"""Compute only the tangent polynomial's controls adjacent to a corner."""

from fractions import Fraction as Q
from math import prod

from diag_tangent_cut2 import KSTAR, build_model, center_e_map
from slack_check import rounded_center
from tangent_stream import BernsteinCompiler, Guard, Specialization, specialized_degree


def corner_controls(poly, box, free, degrees, upper=False):
    """Return controls k_i in {0,1}, or their reflected upper-corner set."""
    free = tuple(free)
    positions = {i: 1 << j for j, i in enumerate(free)}
    assert len(free) == len(degrees) and min(degrees) > 0
    memo = {}

    def compile_node(node):
        key = id(node)
        if key not in memo:
            if node.op == "const":
                values = {0: node.value} if node.value else {}
            elif node.op == "var":
                lo, hi = box[node.value]
                origin, end = (hi, lo) if upper else (lo, hi)
                values = {0: origin} if origin else {}
                if node.value in positions:
                    values[positions[node.value]] = end - origin
                else:
                    assert lo == hi
            else:
                a = compile_node(node.args[0])
                if node.op == "neg":
                    values = {mask: -value for mask, value in a.items()}
                elif node.op == "add":
                    values = a.copy()
                    for mask, value in compile_node(node.args[1]).items():
                        values[mask] = values.get(mask, 0) + value
                elif node.op == "mul":
                    values = {}
                    b = compile_node(node.args[1])
                    for left, x in a.items():
                        for right, y in b.items():
                            if not left & right:
                                mask = left | right
                                values[mask] = values.get(mask, 0) + x*y
                else:
                    raise ValueError(node.op)
            memo[key] = {mask: val for mask, val in values.items() if val}
        return memo[key]

    coefficients = compile_node(poly)
    out = [Q(0)] * (1 << len(free))
    for mask, value in coefficients.items():
        out[mask] = value / prod(d for i, d in enumerate(degrees) if mask & (1 << i))
    for i in range(len(free)):
        for mask in range(len(out)):
            if mask & (1 << i):
                out[mask] += out[mask ^ (1 << i)]
    return out


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    p = rounded_center()
    center = tuple(p.a) + (p.s,)
    anchors = {pair: e.limit_denominator(20) for pair, e in center_e_map(p).items()}
    poly = build_model(KSTAR.numerator, KSTAR.denominator, anchors)["N"]
    free = (0, 1)
    bounds = [(Q(0), Q(1)) if i in free else (x, x) for i, x in enumerate(center)]
    lo, hi = zip(*bounds)
    spec = Specialization(lo, hi, free)
    direct = BernsteinCompiler(spec, Guard(max_seconds=20)).compile(poly)
    degrees = specialized_degree(poly, spec)
    assert direct.degrees == degrees
    for upper in (False, True):
        for mask, value in enumerate(corner_controls(poly, bounds, free, degrees, upper)):
            index = tuple(((d - ((mask >> j) & 1)) if upper else ((mask >> j) & 1))
                          for j, d in enumerate(degrees))
            assert value == direct.coeffs.get(index, Q(0))
    print("PASS exact corner controls against independent two-axis product")

    free = tuple(range(8))
    bounds = [(Q(0), Q(3, 10))]*7 + [(Q(19, 1019), Q(15, 79))]
    lo, hi = zip(*bounds)
    degrees = specialized_degree(poly, Specialization(lo, hi, free))
    for upper in (False, True):
        values = corner_controls(poly, bounds, free, degrees, upper)
        assert len(values) == 256
        assert values[0] == poly.eval(hi if upper else lo)
        print("PASS partial controls", "upper" if upper else "lower",
              "controls", len(values), "negative", sum(v < 0 for v in values),
              "min", float(min(values)))
    print("FULL DOMAIN NOT_CERTIFIED")


if __name__ == "__main__":
    main()
