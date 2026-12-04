"""Check the free obstruction for U_6(q) to U_8(q) by direct group averages."""

import argparse
from collections import Counter
from itertools import groupby
from math import lcm
from pathlib import Path
from runpy import run_path


root = Path(__file__).resolve().parent.parent
third = run_path(str(root / "tools" / "third-boundary.py"))
arith = third["arithmetic"]


def check(q):
    degrees = arith["orbit_degrees"](q, 8)
    levels = arith["class_types"](degrees, 8)
    group3 = levels[3]
    weights = []
    for s in group3:
        multiplicities = Counter(i for i, _ in s if degrees[i] == 1)
        # W3=-1 plus the signed number of scalar lines.
        w3 = -1 + sum((1-(-q)**k)//(q+1) for k in multiplicities.values())
        weights.append((w3, arith["centralizer"](q, degrees, s)))
    common = lcm(*(c for _, c in weights))
    weights3 = [v*(common//c) for v, c in weights]
    column3 = arith["column_function"](q, degrees, group3)
    types = levels[6]
    w6 = []
    small = {s: j for j in range(1, 4) for s in levels[j]}
    lines = {t: sum(v for a, v in third["subgroup_counts"](t, degrees, q).items()
                    if small.get(a) == 1) for t in small}
    for g in types:
        numerator = sum(v*c for v, c in zip(weights3, column3(g)))
        value, rem = divmod(numerator, common)
        if rem:
            raise ArithmeticError(("nonintegral rank-six obstruction", g))
        flags = {t: v for t, v in third["subgroup_counts"](g, degrees, q).items() if t in small}
        formula = sum(v*(-1 if small[t] == 1 else lines[t] if small[t] == 2 else 1-lines[t])
                      for t, v in flags.items())
        if formula != value:
            raise ArithmeticError(("flag formula", g, formula, value))
        w6.append(value)
    sizes = [arith["centralizer"](q, degrees, t) for t in types]
    denominator = lcm(*sizes)
    weights6 = [v*(denominator//c) for v, c in zip(w6, sizes)]
    if sum(v*w for v, w in zip(w6, weights6)) != denominator:
        raise ArithmeticError("the norm of W6 must be one")
    if w6[types.index(((0, 1),)*6)] != q**4*(q-1)**2*(q*q+1)*(q**3-1):
        raise ArithmeticError("degree of W6 at the identity")
    column6 = arith["column_function"](q, degrees, types)
    cubic = degrees.index(3)
    if w6[types.index(((cubic, 2),))] != 1:
        raise ArithmeticError("the normalized cubic indicator must give one")
    if sum(v*c for v, c in zip(weights6, column6(((cubic, 1),)))) != -denominator:
        raise ArithmeticError("the simple cubic column must give minus one")
    # W6 and the centralizers are invariant under simultaneous permutations
    # of orbit labels of the same degree. Test one actual column per orbit.
    visited = set()
    for h in levels[8]:
        shape = tuple(sorted((degrees[i], tuple(k for _, k in parts))
                             for i, parts in groupby(h, key=lambda t: t[0])))
        if shape not in visited:
            if sum(v*c for v, c in zip(weights6, column6(h))):
                raise ArithmeticError(("nonzero boundary pairing", h))
            visited.add(shape)
    print(f"U_6({q}): {len(types)} free evaluations agree; "
          f"{len(levels[8])} target types in {len(visited)} relabelling orbits vanish; "
          "cubic indicator = 1, cubic column = -1")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fields", type=int, nargs="*", help="prime powers (default 2,3)")
    args = parser.parse_args()
    for field in args.fields or (2, 3):
        if not third["prime_power"](field):
            parser.error("expected a prime power")
        check(field)
