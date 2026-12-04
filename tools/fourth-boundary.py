"""Exact fourth-boundary invariant factors and integral character recovery, source rank >= 6."""

import argparse
from collections import Counter
from functools import cache
from math import comb, gcd, lcm
from pathlib import Path
from runpy import run_path


here = Path(__file__).resolve().parent
third = run_path(str(here / "third-boundary.py"))
labels = run_path(str(here / "rank-five-third-recovery.py"))


def paired_row(weight, rank, counts, marks):
    """Complementary flag sums: unmarked pairs, two pairs per line, one per plane or triple."""
    def sign(lower, upper):
        return int(weight == lower) - int(weight == upper)

    row = [sign(rank-4, rank), sign(rank-3, rank-1)]
    for size, mark in marks:
        count = counts.get(mark, 0)
        row.append(sign(rank-4+size, rank)*count)
        if size == 1:
            row.append(sign(rank-2, rank-1)*count)
    return row


def lines(q, degree, shape):
    multiplicities = Counter(i for i, _ in shape if degree[i] == 1)
    return sum((1-(-q)**length)//(1+q) for length in multiplicities.values())


def free_coordinate(q, blocks):
    """Evaluate W6 on one matching rank-six type using only its occupied orbits."""
    orbits = sorted({(d, i) for d, i, _ in blocks})
    degrees = [d for d, _ in orbits]
    positions = {orbit: i for i, orbit in enumerate(orbits)}
    source = tuple(sorted((positions[d, i], length) for d, i, length in blocks))
    value = -lines(q, degrees, source)
    for subtype, count in third["subgroup_counts"](source, degrees, q).items():
        weight = sum(degrees[i]*length for i, length in subtype)
        if weight == 2:
            value += count*lines(q, degrees, subtype)
        if weight == 3:
            value += count*(1-lines(q, degrees, subtype))
    return value


def away_multiplier(q, terms):
    """Part of the finite multiplier prime to q(q^2-1), on the free kernel in rank six."""
    modulus = (q*q + 1) // gcd(2, q*q + 1)
    total = 0
    corrections = Counter()
    for coefficient, blocks in terms:
        total += coefficient
        block_counts = Counter(i for d, i, _ in blocks if d == 1)
        for i, count in block_counts.items():
            corrections[i] += coefficient*((-q)**count - 1)
    divisor = modulus
    if len(corrections) < q+1:
        divisor = gcd(divisor, total)
    for correction in corrections.values():
        divisor = gcd(divisor, total + correction)
    return modulus // divisor


def closed_factors(q, rank=6):
    """Nontrivial invariant factors with multiplicities four before stability."""
    m, M, B = q + 1, q**2 - 1, q**4 - 1
    count = q**3 + 2*q**2 + 3*q + 2
    if rank == 8:
        cubics = (q**3 - q) // 3
        triangles = comb(q, 2)
        squares = count - cubics - triangles - 2
        overlap = int(q == 2)
        factors = [(M, cubics), (q*M, 1), (q**2*M, squares-overlap),
                   (q**2*B, overlap), (q**3*M, triangles-q+overlap),
                   (q**3*B, q-overlap), (q**4*m*B, 1)]
        return [(order, multiplicity) for order, multiplicity in factors if multiplicity]
    if rank == 7:
        cubes = comb(q+2, 2)
        factors = [(M, 1), (q*M, 1), (q**2*M, count-2-cubes),
                   (q**3*M, cubes-q-1), (q**3*B, q-1), (q**3*m*B, 1), (q**3*M*B, 1)]
        # At q=2 the last two orders coincide.
        merged = Counter()
        for order, multiplicity in factors:
            merged[order] += multiplicity
        return list(merged.items())
    if rank != 6:
        raise ValueError("closed factors require source rank six, seven or eight")
    cubic_orbits = (q**3 - q) // 3
    cubes = comb(q, 2) + 2 * int(q == 2)
    squares = count - cubic_orbits - 1 - cubes - q
    return [(q, 1), (q*M, cubic_orbits), (q**2*M, squares),
            (q**3*M, cubes - 1), (q**3*m*B, 1), (q**4*M*B, q)]


@cache
def rank_seven_tests():
    """Keep the fixed core lattices and Hall tables across combinations."""
    lower = run_path(str(here / "rank-seven-fourth-local-tests.py"))
    standard = run_path(str(here / "rank-seven-fourth-standard.py"))
    triangle = run_path(str(here / "rank-seven-fourth-triangle.py"))
    coprime = run_path(str(here / "rank-six-fourth-coprime.py"))
    return lower["lower_orders"], standard["cube_order"], triangle["cube_order"], coprime["recovery"]


def rank_seven_orders(q, terms):
    """The two least multipliers for a signed list of rank-seven class values."""
    lower, standard, triangle, coprime = rank_seven_tests()
    terms = list(terms)
    short, square = lower(q, terms)
    cube = lcm(standard(q, terms), triangle(q, terms))
    _, other = coprime(q, terms, rank=7)
    return lcm(short, square, cube), other


@cache
def rank_eight_tests():
    local = run_path(str(here / "rank-eight-fourth-local-tests.py"))
    coprime = run_path(str(here / "rank-six-fourth-coprime.py"))
    return local["local_orders"], local["single_order"], coprime["recovery"]


def rank_eight_orders(q, terms):
    """The two least multipliers for a signed list of rank-eight class values."""
    local, single, coprime = rank_eight_tests()
    terms = list(terms)
    if len(terms) == 1:
        n, blocks = terms[0]
        defining = single(q, blocks)
        other = (q+1)*(q**4-1)
        return defining//gcd(defining, n), other//gcd(other, n)
    _, other = coprime(q, terms, rank=8)
    return lcm(*local(q, terms)), other


def recovery_data(q, rank=6):
    if rank < 6 or not third["prime_power"](q):
        raise ValueError("a prime power and source rank at least six are required")
    data = third["source_data"](q, rank, (1, 2, 3), paired_row)
    group_order, constraints, relations, indicators, types = data
    if rank == 6:
        degrees = third["arithmetic"]["orbit_degrees"](q, 3)
        levels = third["arithmetic"]["class_types"](degrees, 3)
        # On top injections the second unmarked and second line coordinates
        # are zero. These coefficients give the missing character W_6.
        free_weights = [0, 0] + [v for _ in levels[1] for v in (1, 0)]
        free_weights += [-lines(q, degrees, t) for t in levels[2]]
        free_weights += [lines(q, degrees, t)-1 for t in levels[3]]
        free_values = [sum(x*y for x, y in zip(row, free_weights)) for row in indicators]
        # U maps to -1 in the free quotient. Passing to the other coordinates
        # identifies its kernel with a free module of width one less.
        for rows in (relations, indicators):
            for row in rows:
                del row[1]
    else:
        free_values = [0]*len(types)
    torsion, _, finite_order = third["finite_recovery"](q, rank, data)

    def recovery(terms):
        terms = list(terms)
        if any(not 0 <= i < len(types) for _, i in terms):
            raise ValueError("invalid source class ID")
        obstruction = sum(n*free_values[i] for n, i in terms)
        return obstruction, None if obstruction else finite_order(terms)

    return torsion, types, recovery


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("q", type=int, help="prime power")
    parser.add_argument("--rank", type=int, default=6)
    parser.add_argument("--term", nargs=2, action="append", default=[],
                        metavar=("COEFFICIENT", "CLASS"),
                        help="inverse-labelled blocks degree.label:length, or a zero-based numeric ID")
    parser.add_argument("--classes", action="store_true", help="show individual free coordinates and multipliers")
    fast = parser.add_mutually_exclusive_group()
    fast.add_argument("--free-only", action="store_true",
                      help="test rational recovery using block labels without enumerating the groups")
    fast.add_argument("--away", action="store_true",
                      help="compute the multiplier part coprime to q(q^2-1) in rank six from block labels")
    fast.add_argument("--closed", action="store_true",
                      help="give the closed invariant factors and least multiplier in ranks six through eight")
    args = parser.parse_args()
    if args.rank < 6 or not third["prime_power"](args.q):
        parser.error("a prime power and source rank at least six are required")
    inventory = labels["orbit_inventory"](args.q, args.rank)
    if args.free_only or args.away or args.closed:
        if args.away and args.rank != 6:
            parser.error("--away requires source rank six")
        if args.closed and args.rank not in (6, 7, 8):
            parser.error("--closed requires source rank six, seven or eight")
        if args.classes or any(s.isdecimal() for _, s in args.term):
            parser.error("the fast recovery tests take block labels; class indices need the full enumeration")
        try:
            marked = [(int(n), labels["parse_class"](s, inventory)) for n, s in args.term]
        except ValueError as error:
            parser.error(str(error))
        if args.closed:
            print(f"free rank {int(args.rank == 6)}; finite invariant factors (order: multiplicity):",
                  dict(closed_factors(args.q, args.rank)))
            if not marked:
                raise SystemExit
        value = sum(n*free_coordinate(args.q, t) for n, t in marked) if args.rank == 6 else 0
        print(f"free coordinate {value}; positive multiplier exists: {value == 0}")
        if args.away and value == 0:
            print(f"part of the least multiplier coprime to q(q^2-1): {away_multiplier(args.q, marked)}")
        if args.closed and value == 0:
            if args.rank == 8:
                local_order, other_order = rank_eight_orders(args.q, marked)
            elif args.rank == 7:
                local_order, other_order = rank_seven_orders(args.q, marked)
            else:
                defining = run_path(str(here / "rank-six-fourth-local-tests.py"))
                coprime = run_path(str(here / "rank-six-fourth-coprime.py"))
                _, local_orders = defining["recovery"](args.q, marked)
                _, other_order = coprime["recovery"](args.q, marked)
                local_order = lcm(*local_orders)
            print(f"defining part {local_order}; coprime part {other_order}")
            print(f"least positive uniform multiplier {local_order * other_order}")
        raise SystemExit
    try:
        factors, types, recovery = recovery_data(args.q, args.rank)
        degrees = third["arithmetic"]["orbit_degrees"](args.q, args.rank)
        starts = {d: degrees.index(d) for d in set(degrees)}
        index = {t: i for i, t in enumerate(types)}
        terms = []
        for coefficient, text in args.term:
            if text.isdecimal():
                i = int(text)
            else:
                blocks = labels["parse_class"](text, inventory)
                i = index[tuple(sorted((starts[d]+j, k) for d, j, k in blocks))]
            terms.append((int(coefficient), i))
        obstruction, multiplier = recovery(terms)
    except ValueError as error:
        parser.error(str(error))
    print(f"U_{args.rank}({args.q}): {len(types)} classes; free rank {int(args.rank == 6)}; "
          f"finite invariant factors {dict(Counter(factors))}")
    if terms:
        result = "none (infinite order)" if multiplier is None else str(multiplier)
        print(f"free coordinate {obstruction}; least positive multiplier {result}")
    if args.classes:
        for i, t in enumerate(types):
            obstruction, multiplier = recovery([(1, i)])
            print(f"{i} {t}  free {obstruction}  multiplier {multiplier}")
