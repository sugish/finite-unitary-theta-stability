"""Check the residual-source proof on actual U_3(q) Weil columns."""

import argparse
from pathlib import Path
from runpy import run_path


root = Path(__file__).resolve().parent.parent
smith = run_path(str(root / "test" / "rank-five-third.py"))
arith = smith["arith"]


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
    print(f"q={q}: {len(low)} lower columns have rank {observed} in the "
          f"{len(layers[3])}-dimensional stable rank-three lattice modulo {p}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("q", type=int, nargs="*", help="prime powers (default 2,3,4,5,7)")
    args = parser.parse_args()
    for q in args.q or (2,3,4,5,7):
        check(q)
