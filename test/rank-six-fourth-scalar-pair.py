"""Check the mixed-plane identity by transferring the rank-one and rank-two relations."""

import argparse
from collections import Counter
from fractions import Fraction
from pathlib import Path
from runpy import run_path


edge = run_path(str(Path(__file__).with_name("rank-six-fourth-edges.py")))
fourth, source, arithmetic = (edge[name] for name in ("fourth", "source", "arithmetic"))


def check(q):
    degrees = arithmetic["orbit_degrees"](q, 6)
    levels = arithmetic["class_types"](degrees, 6)
    a, b, c = [t[0][0] for t in levels[1][:3]]
    plane = ((a, 1), (b, 1))
    triple = plane + ((c, 1),)
    local = ((c, 3),)
    m, n, big_m = q+1, q*(q+1), q*q-1
    marks = [(d, t) for d in (1, 2, 3) for t in levels[d]]
    keys = [("x", ()), ("u", ())]
    for d, t in marks:
        keys.extend((k, t) for k in {1: ("y", "v"), 2: ("z",), 3: ("t",)}[d])

    def transfer(j):
        inputs = {(): m if j == 5 else big_m}
        inputs.update({s: 1 if j == 5 else -1 for s in levels[1]})
        if j == 4:
            inputs.update({s: -1 for s in levels[2] if len(s) == 1 or s[0] != s[1]})
        kernels = [(1, plane+((c, j-2),)), (-1, ((a, 1), (c, j-1))),
                   (-1, ((b, 1), (c, j-1))), (1, ((c, j),))]
        raw = Counter()
        for scalar, kernel in kernels:
            for s, coeff in inputs.items():
                for t, prob in edge["hall_product"](q, degrees, kernel, s).items():
                    raw[t] += q**(6-j)*scalar*coeff*prob
        row, signed = Counter(), {}
        for t, val in raw.items():
            if not val:
                continue
            if Fraction(val).denominator != 1:
                raise ArithmeticError((j, t, "transfer denominator"))
            d = sum(degrees[i]*k for i, k in t)
            signed[t] = (-1)**d*arithmetic["centralizer"](q, degrees, t)*val
            counts = source["subgroup_counts"](t, degrees, q)
            for key, coeff in zip(keys, fourth["paired_row"](d, 6, counts, marks)):
                row[key] += coeff*val
        return row, signed

    low, signed_low = transfer(5)
    high, signed_high = transfer(4)
    for s in levels[6]:
        counts = source["subgroup_counts"](s, degrees, q)
        for signed in (signed_low, signed_high):
            if sum(num*signed.get(t, 0) for t, num in counts.items()):
                raise ArithmeticError((q, s, "nonzero source relation"))

    tangent = Counter()
    for scalar in levels[1]:
        for t, coeff in edge["hall_product"](q, degrees, plane, scalar).items():
            tangent["t", t] += q*coeff
    expected = Counter({("z", plane): -q*m})
    expected.subtract(tangent)
    if low != expected:
        raise ArithmeticError((q, "rank-one transfer"))
    expected = Counter({("z", plane): big_m+n, ("t", triple): big_m, ("t", local): -big_m})
    expected.update(tangent)
    if any(high[k] != q*q*expected[k] for k in keys):
        raise ArithmeticError((q, "rank-two transfer"))
    final = {("z", plane): 1, ("t", triple): 1, ("t", local): -1}
    if any(high[k]+q*q*low[k] != q*q*big_m*final.get(k, 0) for k in keys):
        raise ArithmeticError((q, "mixed-plane identity"))
    print(f"q={q}: both source identities on {len(levels[6])} classes; "
          f"the three remaining mark coefficients are +{q*q*big_m}, +{q*q*big_m}, -{q*q*big_m}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("q", type=int, nargs="+", help="prime powers")
    for q in parser.parse_args().q:
        if not source["prime_power"](q):
            parser.error("q must be a prime power")
        check(q)
