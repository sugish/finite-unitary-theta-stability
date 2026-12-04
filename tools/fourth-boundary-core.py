"""Universal two-alphabet matrices for fourth-boundary torsion away from the characteristic."""

from collections import Counter
from functools import cache
from itertools import chain
from pathlib import Path
from runpy import run_path


@cache
def partitions(n, limit=None):
    if n == 0:
        return ((),)
    return tuple((j,) + t for j in range(1, min(n, limit or n) + 1)
                 for t in partitions(n-j, j))


@cache
def types(n):
    # Positive parts index the reference alphabet B, negative parts the mass alphabet Z.
    return tuple(tuple(sorted(b + tuple(-j for j in a))) for k in range(n+1)
                 for b in partitions(k) for a in partitions(n-k))


def add_scaled(out, poly, coeff):
    for key, value in poly.items():
        out[key] = out.get(key, 0) + coeff * value
        if not out[key]:
            del out[key]


def product(a, b, bound):
    out = {}
    for mu, x in a.items():
        for nu, y in b.items():
            if sum(map(abs, mu)) + sum(map(abs, nu)) <= bound:
                key = tuple(sorted(mu + nu))
                out[key] = out.get(key, 0) + x*y
    return {k: v for k, v in out.items() if v}


def matrices(q, rank=6, gap=2):
    """Rows for the stable span and the single target, in a common ambient basis."""
    target = rank + gap
    x = -q
    mass = [{(): 1}] + [{(-j,): 1} for j in range(1, rank+1)]
    g = [{(): 1}]
    for j in range(1, rank+1):
        row = {(-j,): x**j - 1}
        for i in range(1, j):
            add_scaled(row, product(g[i], mass[j-i], rank), -1)
        g.append(row)
    translated = {}
    for j in range(1, target+1):
        translated[j] = {(): 1, **{(k,): 1 for k in range(1, min(j, rank)+1)}}
        row = {}
        for k in range(min(j, rank)+1):
            d = j-k
            add_scaled(row, g[k], (q+1)*q**(d-1) if d else 1)
        translated[-j] = row
    output = types(rank)

    def pad(poly):
        result = {}
        for key, value in poly.items():
            pad_weight = rank-sum(map(abs, key))
            monomial = tuple(sorted(key + ((-pad_weight,) if pad_weight else ())))
            result[monomial] = result.get(monomial, 0) + value
        return [result.get(key, 0) for key in output]

    def span(mu, at_target):
        poly = {(): 1}
        for j in mu:
            factor = translated[j] if at_target else (g[-j] if j < 0 else {(j,): 1})
            poly = product(poly, factor, rank)
        return pad(poly)

    stable = [span(mu, False) for mu in chain.from_iterable(types(k) for k in range(rank+1))]
    boundary = [span(mu, True) for mu in types(target)]
    return stable, boundary


def invariants(q, rank, gap=2):
    smith = run_path(str(Path(__file__).resolve().parents[1] / "test" / "rank-five-third.py"))
    stable, boundary = matrices(q, rank, gap)
    basis, pivots = smith["echelon"](stable, len(types(rank)))
    assert len(basis) == len(pivots) == len(types(rank))
    reduced = [smith["arith"]["coordinates"](row, basis) for row in boundary]
    if any(row is None for row in reduced):
        raise ArithmeticError("boundary outside stable span")
    relations, pivots = smith["echelon"](reduced, len(basis))
    factors = smith["quotient"](relations, pivots, len(basis))[0]
    p = next((i for i in range(2, q+1) if q % i == 0))
    result = []
    for d in factors:
        while d and d % p == 0:
            d //= p
        if d != 1:
            result.append(d)
    return result


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("q", type=int)
    parser.add_argument("--rank", type=int, choices=range(3, 9), default=6)
    parser.add_argument("--gap", type=int, choices=(2, 3, 4), default=2)
    args = parser.parse_args()
    prime_power = run_path(str(Path(__file__).with_name("second-boundary-recovery.py")))["prime_power"]
    if not prime_power(args.q):
        parser.error("q must be a prime power")
    print(dict(Counter(invariants(args.q, args.rank, args.gap))))
