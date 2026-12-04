"""Recompute the second-layer rank on individually labelled line, plane and triple marks."""

from collections import Counter
from functools import cache
from itertools import combinations, combinations_with_replacement
import argparse
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
third = run_path(str(HERE.parent / "tools" / "third-boundary.py"))
arith = third["arithmetic"]


def add(*weighted):
    result = Counter()
    for coefficient, vector in weighted:
        for key, value in vector.items():
            result[key] += coefficient * value
    return {key: value for key, value in result.items() if value}


class ModularSpan:
    def __init__(self, prime):
        self.prime = prime
        self.pivots = {}

    def insert(self, vector):
        row = {key: x % self.prime for key, x in vector.items() if x % self.prime}
        while row:
            key = min(row)
            pivot = self.pivots.get(key)
            if pivot is None:
                unit = pow(row[key], -1, self.prime)
                self.pivots[key] = {k: unit*y % self.prime for k, y in row.items()}
                return
            value = row[key]
            for k, y in pivot.items():
                coeff = (row.get(k, 0) - value*y) % self.prime
                if coeff:
                    row[k] = coeff
                else:
                    row.pop(k, None)

    def __len__(self):
        return len(self.pivots)


def check(q):
    if not third["prime_power"](q):
        raise ValueError("a prime power is required")
    p = min(arith["prime_divisors"](q))
    degrees = arith["orbit_degrees"](q, 3)
    layers = arith["class_types"](degrees, 3)
    scalars = [i for i, d in enumerate(degrees) if d == 1]
    base = scalars[0]
    lines = {i: {((i, 1),): 1} for i in scalars}
    m = len(scalars)
    n2 = sum(d == 2 for d in degrees)
    n3 = sum(d == 3 for d in degrees)

    @cache
    def quotients_by_line(label, weight):
        # The number shortening a particular length k is
        # X^(number longer) times [number of length k]_X at the signed parameter X.
        target = {}
        for shape in layers[weight+1]:
            sizes = Counter(k for i, k in shape if i == label)
            entries = []
            for k, count in sizes.items():
                longer = sum(n for h, n in sizes.items() if h > k)
                ways = (-q)**longer * sum((-q)**j for j in range(count))
                reduced = list(shape)
                reduced.remove((label, k))
                if k > 1:
                    reduced.append((label, k-1))
                entries.append((tuple(sorted(reduced)), ways % p))
            target[shape] = entries
        return target

    def multiply_line(i, weight, vector):
        result = {}
        for target, options in quotients_by_line(i, weight).items():
            value = sum(n * vector.get(shape, 0) for shape, n in options)
            if value % p:
                result[target] = value % p
        return result

    planes = []
    for i, j in combinations_with_replacement(scalars, 2):
        planes.append(((i, j), multiply_line(i, 1, lines[j])))
    planes.extend(((h,), {((h, 1),): 1}) for h, d in enumerate(degrees) if d == 2)
    base_plane = planes[0][1]
    span = ModularSpan(p)

    def put(**families):
        span.insert({(name, key): x for name, values in families.items() for key, x in values.items()})

    for i in scalars[1:]:
        delta = add((1, lines[i]), (-1, lines[base]))
        def multiply_delta(weight, vector):
            return add((1, multiply_line(i, weight, vector)), (-1, multiply_line(base, weight, vector)))

        # Full basis of the rank-five rows with epsilon Y + epsilon Z = 0.
        for j in scalars[1:]:
            y = add((1, lines[j]), (-1, lines[base]))
            put(z=multiply_delta(1, y))
        for _, plane in planes[1:]:
            z = add((1, plane), (-1, base_plane))
            put(t=multiply_delta(2, z))
        put(v=delta, z=add((-1, multiply_delta(1, lines[base]))), t=multiply_delta(2, base_plane))

    for _, plane in planes[1:]:
        u = add((1, plane), (-1, base_plane))
        put(z=u, t=add((-1, multiply_line(base, 2, u))))

    for a in scalars:
        # Use the full plane basis subject to its one augmentation condition.
        # A term involving a gives the line factor B; all other terms give U.
        def split(key, plane):
            if a not in key:
                return {}, plane
            remaining = list(key)
            remaining.remove(a)
            return lines[remaining[0]], {}

        b0, u0 = split(*planes[0])
        for key, plane in planes[1:]:
            b, u = split(key, plane)
            b, u = add((1, b), (-1, b0)), add((1, u), (-1, u0))
            put(v=b, z=u, t=add((-1, multiply_line(a, 2, u))))
        put(x={(): 1}, y=add((-1, lines[a])), v=lines[a])

    prior = len(span)
    table = json.loads((HERE / "rank-six-fourth-q3.json").read_text(encoding="utf-8"))
    case = next(c for c in table["certificates"] if p in c["primes"] or (p > 5 and not c["primes"]))
    marks = table["marks"] | case.get("additional_marks", {})

    @cache
    def paired(a, b):
        values = {}
        for name, grade in (("y", 1), ("v", 1), ("z", 2), ("t", 3)):
            for shape in layers[grade]:
                by_label = {i: tuple(sorted((k for label, k in shape if label == i), reverse=True))
                            for i, _ in shape}
                apart, bpart = by_label.pop(a, ()), by_label.pop(b, ())
                if apart == bpart:
                    continue
                sign = 1 if apart > bpart else -1
                partition = lambda t: "".join(str(k) for k in t) or "-"
                residual = sorted((degrees[i], t) for i, t in by_label.items())
                parts = [partition(max(apart, bpart)), partition(min(apart, bpart))]
                parts.extend(f"{d}:{partition(t)}" for d, t in residual)
                poly = marks.get(name + ":" + "/".join(parts), [])
                if poly:
                    values[name, shape] = sign*poly[0]
        return values

    for i, j in combinations(scalars[1:], 2):
        span.insert(add((1, paired(i, j)), (1, paired(j, base)), (1, paired(base, i))))
    k3 = len(layers[3])
    expected = k3 - n3 - 1
    if prior != expected-(m-1)*(m-2)//2 or len(span) != expected:
        raise ArithmeticError((q, prior, len(span), expected))
    print(f"q={q}: {prior} independent rows from removals and scalar products, "
          f"{len(span)-prior} additional triangle rows, total {len(span)} of {k3} torsion factors")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("q", type=int, nargs="*", help="prime powers (default 2, 3, 4, 5)")
    for q in parser.parse_args().q or (2, 3, 4, 5):
        check(q)
