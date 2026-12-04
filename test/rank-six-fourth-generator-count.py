"""Check the residual-source proof on actual U_3(q) Weil columns."""

import argparse
from pathlib import Path
from runpy import run_path
from math import gcd


root = Path(__file__).resolve().parent.parent
smith = run_path(str(root / "test" / "rank-five-third.py"))
arith = smith["arith"]
fourth = run_path(str(root / "tools" / "fourth-boundary.py"))


def short_witnesses(q, grades, layers, prime):
    m, x = q+1, -q
    # Evaluate the rank-three residual identity with integer multiplier
    # q*m*(q²-1), which is q times a p-unit.
    multiplier = q*m*(q*q-1)
    for source in layers[3]:
        counts = fourth["third"]["subgroup_counts"](source, grades, q)
        row = sum(multiplier*counts.get(t, 0) for t in layers[2])
        row -= sum(multiplier*counts.get(t, 0) for t in layers[1])
        if row:
            raise ArithmeticError(("one/plane residual identity", source))
    cubic = grades.index(3)
    shapes = [((0,3),), ((0,1),(0,2)), ((0,1),)*3, ((cubic,1),)]
    triple = 1+x+x*x
    weights = [x*triple, -triple, 1, -x**3]
    marks = [fourth["third"]["subgroup_counts"](t, grades, q) for t in shapes]
    for t in (u for layer in layers[:3] for u in layer):
        if sum(a*z.get(t, 0) for a,z in zip(weights, marks)):
            raise ArithmeticError(("nonzero residual mark of pure-removal array", t))
    numerators = [arith["centralizer"](q, grades, t)*a for t,a in zip(shapes,weights)]
    if any(a % x**3 for a in numerators) or gcd(numerators[0]//x**3, prime) != 1:
        raise ArithmeticError("nonintegral array or nonunit regular-triple entry")
    r = [1] + [m*q**(j-1) for j in range(1,7)]
    for d,lo,hi in ((0,2,6),(0,3,5),(1,3,6),(1,4,5),(2,4,6),(3,5,6)):
        if (r[lo-d]-r[hi-d]) % q:
            raise ArithmeticError("a regular-target coefficient is not divisible by q")
    if gcd((r[2]-r[3])//q, prime) != 1:
        raise ArithmeticError("nonunit regular-target witness")


def rank_mod(rows, prime):
    pivots = {}
    for row in rows:
        v = [x % prime for x in row]
        for i in range(len(v)):
            if not v[i]:
                continue
            if i not in pivots:
                unit = pow(v[i], -1, prime)
                pivots[i] = [unit*x % prime for x in v]
                break
            c = v[i]
            v = [(x-c*y) % prime for x,y in zip(v,pivots[i])]
    return len(pivots)


def check(q):
    ps = list(arith["prime_divisors"](q))
    if len(ps) != 1:
        raise ValueError("expected a prime power")
    p = ps[0]
    ds = arith["orbit_degrees"](q, 3)
    layers = arith["class_types"](ds, 3)
    actual = arith["column_function"](q, ds, layers[3])
    low = [actual(t) for layer in layers[:3] for t in layer]
    all_rows = low + [actual(t) for t in layers[3]]
    basis = arith["integer_row_basis"](all_rows)
    coords = [arith["coordinates"](v, basis) for v in low]
    observed = rank_mod(coords, p)
    if observed != len(low)-1:
        raise ArithmeticError(("rank-three low span", q, observed, len(low)-1))
    short_witnesses(q, ds, layers, p)
    print(f"q={q}: {len(low)} lower columns have rank {observed} in the "
          f"{len(layers[3])}-dimensional stable rank-three lattice modulo {p}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("q", type=int, nargs="*", help="prime powers (default 2,3,4,5,7)")
    args = parser.parse_args()
    for q in args.q or (2,3,4,5,7):
        check(q)
