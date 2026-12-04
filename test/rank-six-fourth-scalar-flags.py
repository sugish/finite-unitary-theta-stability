"""Check the scalar flag witnesses and the necessary q^2 congruences at rank six."""

import argparse
from collections import Counter
from functools import cache
from itertools import combinations_with_replacement
from math import gcd
from pathlib import Path
from runpy import run_path


root = Path(__file__).resolve().parents[1]
fourth = run_path(str(root / "tools" / "fourth-boundary.py"))


@cache
def remove(q, shape, label):
    """Hall coefficients for removing a socle line of each possible height."""
    lengths = Counter(k for i, k in shape if i == label)
    result = []
    for k, multiplicity in lengths.items():
        higher = sum(n for t, n in lengths.items() if t > k)
        coefficient = (-q)**higher * (1 - (-q)**multiplicity) // (q + 1)
        quotient = list(shape)
        quotient.remove((label, k))
        if k > 1:
            quotient.append((label, k-1))
        result.append((tuple(sorted(quotient)), coefficient))
    return tuple(result)


@cache
def flags(q, shape, labels, base):
    if not labels:
        return 1
    value = 0
    for s, sign in ((labels[0], 1), (base, -1)):
        for smaller, count in remove(q, shape, s):
            value += sign * count * flags(q, smaller, labels[1:], base)
    return value


def check(q, verify_orders):
    if not fourth["third"]["prime_power"](q):
        raise ValueError("expected a prime power")
    # Labels 0,1 represent the distinct reserved scalars a,b.
    c, base = 2, 1
    triples = list(combinations_with_replacement(range(2, q+1), 3))
    for t in triples:
        multiplicities = Counter(t)
        multiplicities[c] += 2
        target = tuple(sorted(multiplicities.items()))
        for s in triples:
            compatible = all(n <= multiplicities[i] for i, n in Counter(s).items())
            value = flags(q, target, s, base)
            if value != int(compatible) or (s != t and value and s.count(c) <= t.count(c)):
                raise ArithmeticError(("wrong triangular flag entry", q, t, s, value))
    print(f"q={q}: {len(triples)} independent flags, unitriangular witness matrix")
    if not verify_orders:
        return
    _, types, recovery = fourth["recovery_data"](q)
    degrees = fourth["third"]["arithmetic"]["orbit_degrees"](q, 6)
    # J_2(P_3) has free value one and no scalar line. Subtracting it
    # clears any free obstruction without changing the three-line tests.
    cubic = types.index(((degrees.index(3), 2),))
    for j, shape in enumerate(types):
        free, _ = recovery([(1, j)])
        cleared, order = recovery([(1, j), (-free, cubic)])
        divisor = gcd(q*q, *(flags(q, shape, t, base) for t in triples))
        if cleared or order is None or order % (q*q // divisor):
            raise ArithmeticError(("flag obstruction missed by exact recovery", q, shape))
    print(f"q={q}: flag obstruction divides the multiplier on {len(types)} free-corrected classes")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fields", type=int, nargs="*", default=[2, 3])
    parser.add_argument("--witnesses-only", action="store_true")
    args = parser.parse_args()
    for field in args.fields:
        check(field, not args.witnesses_only)
