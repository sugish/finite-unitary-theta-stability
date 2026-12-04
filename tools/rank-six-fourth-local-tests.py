"""Local marked recovery tests for the four-step lift U_6(q) to U_8(q)."""

import argparse
from collections import Counter
from functools import cache
from itertools import combinations
import json
from math import gcd, lcm
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
fourth = run_path(str(HERE / "fourth-boundary.py"))
third = fourth["third"]
rank_five = fourth["labels"]
rank_six = run_path(str(HERE / "rank-six-third-recovery.py"))


@cache
def submarks(q, shape):
    orbits = sorted({(d, i) for d, i, k in shape})
    index = {key: i for i, key in enumerate(orbits)}
    degrees = [d for d, i in orbits]
    raw = tuple(sorted((index[d, i], k) for d, i, k in shape))
    out = {}
    for sub, value in third["subgroup_counts"](raw, degrees, q).items():
        if sum(degrees[l]*k for l, k in sub) <= 3:
            out[tuple(sorted((*orbits[l], k) for l, k in sub))] = value
    return out


@cache
def remove_line(q, shape, a):
    """Signed counts of each quotient by a line with label a."""
    sizes = Counter(k for d, i, k in shape if (d, i) == (1, a))
    out = {}
    for k, count in sizes.items():
        h = list(shape)
        h.remove((1, a, k))
        if k > 1:
            h.append((1, a, k-1))
        larger = sum(v for s, v in sizes.items() if s > k)
        out[tuple(sorted(h))] = (-q)**larger * sum((-q)**j for j in range(count))
    return out


def pure_planes(q, counts):
    """Gcd over the genuine pure-plane array, evaluated through triple marks."""
    adjusted = Counter()
    for shape, value in counts.items():
        weight = sum(d*k for d, i, k in shape)
        if weight == 2:
            adjusted[shape] += value
        if weight == 3:
            for quotient, n in remove_line(q, shape, 0).items():
                adjusted[quotient] -= (q+1)*value*n
    simple, jordan, double, mixed, quadratic = (Counter() for _ in range(5))
    for shape, value in adjusted.items():
        for d, i, _ in shape:
            if d == 1:
                simple[i] = 0  # retain every used scalar in the mixed-pair gcd
        d, i, k = shape[0]
        if d == 2:
            quadratic[i] += value
        elif k == 2:
            jordan[i] += value
        elif i == shape[1][1]:
            double[i] += value
        else:
            mixed[i, shape[1][1]] += value
    _, _, divisor = rank_five["reduced_coordinates"](q, (simple, jordan, double, mixed, quadratic))
    return q*q // gcd(q*q, divisor)


@cache
def table(q, d):
    doc = json.loads((HERE.parent / "test" / f"rank-six-fourth-q{d}.json").read_text(encoding="utf-8"))
    p = next((p for p in (2, 3, 5) if q % p == 0), None)
    cert = next(c for c in doc["certificates"] if p in c["primes"] or (not p and not c["primes"]))
    rows = doc["marks"] | cert.get("additional_marks", {})
    return {key: sum(value*q**i for i, value in enumerate(poly)) % q**d for key, poly in rows.items()}


def signed_table_value(rows, a, b, counts):
    def tag(part):
        return "".join(map(str, part)) if part else "-"
    value = 0
    for shape, n in counts.items():
        grade = sum(d*k for d, i, k in shape)
        if not grade:
            continue
        parts = {}
        for d, i, k in reversed(shape):
            parts.setdefault((d, i), []).append(k)
        left, right = parts.pop((1, a), []), parts.pop((1, b), [])
        if left == right:
            continue
        profile = [tag(max(left, right)), tag(min(left, right))]
        profile.extend(f"{d}:{tag(t)}" for d, t in sorted((d, t) for (d, i), t in parts.items()))
        name = ("", "y", "z", "t")[grade] + ":" + "/".join(profile)
        value += (1 if left > right else -1) * n * rows.get(name, 0)
    return value


@cache
def exceptional_cubic_rows():
    """For q=2 extract all three modulus-eight coordinates once from the source lattice."""
    _, constraints, relations, _, _ = third["source_data"](2, 6, (1, 2, 3), fourth["paired_row"])
    for row in relations:
        del row[1]  # primitive free generator
    width = len(relations[0])
    matrix = third["local_relations"](constraints, relations, 2, 2**15)
    changes = third["local_diagonal"](matrix, 32, width)
    if changes is None or sum(power == 8 for power, _, _ in changes) != 3:
        raise ArithmeticError("exceptional rank-six Smith pivot count")
    degrees = third["arithmetic"]["orbit_degrees"](2, 3)
    layers = third["arithmetic"]["class_types"](degrees, 3)
    starts = {d: degrees.index(d) for d in set(degrees)}
    shapes = [()] + [v for t in layers[1] for v in (t, None)] + layers[2] + layers[3]
    basis = []
    for shape in shapes:
        basis.append(None if shape is None else tuple(sorted(
            (degrees[i], i-starts[degrees[i]], k) for i, k in shape)))
    return changes, basis


def q2_extra(counts):
    changes, basis = exceptional_cubic_rows()
    vec = [counts.get(shape, 0) for shape in basis]
    order = 1
    for i, (power, swap, tail) in enumerate(changes):
        vec[i], vec[swap] = vec[swap], vec[i]
        if power == 8:
            order = lcm(order, 8 // gcd(8, vec[i]))
        vec[i+1:] = [(y-vec[i]*z) % 32 for y, z in zip(vec[i+1:], tail)]
    return order


def recovery(q, terms):
    """Return the free coordinate and four orders whose lcm is the full p-primary order."""
    terms = [(n, tuple(sorted(shape))) for n, shape in terms if n]
    free = sum(n*fourth["free_coordinate"](q, shape) for n, shape in terms)
    if free:
        return free, None
    counts = Counter()
    for n, shape in terms:
        for mark, value in submarks(q, shape).items():
            counts[mark] += n*value

    cubic = [n for shape, n in counts.items() if len(shape) == 1 and shape[0][0] == 3]
    scalar = sum(n for n, shape in terms if sum(k for d, i, k in shape if (d, i) == (1, 0)) >= 3)
    short = q // gcd(q, scalar, *cubic)
    square = pure_planes(q, counts)

    # Representatives of ordered pairs under permutations fixing all input labels and the base.
    used = {i for n, shape in terms for d, i, k in shape if d == 1} | {0}
    unused = (i for i in range(q+1) if i not in used)
    scalars = sorted(used | {i for _, i in zip(range(2), unused)})
    for a in scalars:
        product_terms = [(n*(-q)**sum((d, i) == (1, a) for d, i, k in shape), shape)
                         for n, shape in terms]
        full, _ = rank_six["recovery"](q, product_terms)
        square = lcm(square, gcd(q*q, full))
        if a == 0:
            continue
        removed = Counter()
        for n, shape in terms:
            for label, sign in ((a, 1), (0, -1)):
                for quotient, value in remove_line(q, shape, label).items():
                    removed[quotient] += sign*n*value
        _, characteristic, _ = rank_five["recovery"](q, [(n,t) for t,n in removed.items()])
        square = lcm(square, characteristic)

    rows3, rows4 = table(q, 3), table(q, 4)
    fourth_values = [signed_table_value(rows4, a, 0, counts) for a in scalars[1:]]
    edges = {a: signed_table_value(rows3, a, 0, counts) for a in scalars[1:]}
    triangles = [signed_table_value(rows3, a, b, counts)+edges[b]-edges[a]
                 for a, b in combinations(scalars[1:], 2)]
    third_order = q**3 // gcd(q**3, *triangles)
    if q == 2:
        third_order = lcm(third_order, q2_extra(counts))
    fourth_order = q**4 // gcd(q**4, *fourth_values)
    return 0, (short, square, third_order, fourth_order)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("q", type=int, help="a prime power")
    parser.add_argument("--term", nargs=2, action="append", default=[], metavar=("COEFFICIENT", "CLASS"))
    args = parser.parse_args()
    if not third["prime_power"](args.q):
        parser.error("a prime power is required")
    try:
        inventory = rank_five["orbit_inventory"](args.q, 6)
        terms = [(int(n), rank_five["parse_class"](text, inventory)) for n, text in args.term]
        free, values = recovery(args.q, terms)
    except ValueError as exc:
        parser.error(str(exc))
    print(f"free coordinate {free}")
    if values is not None:
        print("orders in the four local tests:", *values)
        print("defining-characteristic part of the least multiplier:", lcm(*values))
