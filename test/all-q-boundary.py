"""Recompute selected boundary quotients from all Weil columns. Python 3.10+."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from itertools import chain, combinations
from math import prod


def require(test, message):
    if not test:
        raise ArithmeticError(message)


def orbit_degrees(q, bound):
    counts = {}
    for d in range(1, bound + 1):
        fixed = q**d - (-1)**d
        fixed -= sum(k * v for k, v in counts.items() if d % k == 0)
        counts[d], remainder = divmod(fixed, d)
        require(counts[d] >= 0 and remainder == 0, "invalid orbit inventory")
    return [d for d, count in counts.items() for _ in range(count)]


def class_types(degrees, bound):
    # Add a part of size k on this orbit any number of times. Increasing
    # weight within each pass gives every multipartition exactly once.
    levels = [[] for _ in range(bound + 1)]
    levels[0].append(())
    for orbit, d in enumerate(degrees):
        for k in range(1, bound // d + 1):
            part = (orbit, k)
            for n in range(k * d, bound + 1):
                levels[n].extend(t + (part,) for t in levels[n - k * d])
    return levels


def column_function(q, degrees, sources):
    # Inverse-orbit labels on the source are just a coordinate permutation.
    # For each target block k the fixed tensor dimension contributed by a
    # matching source block j is d * min(j,k).
    @cache
    def dimension(orbit, k):
        return tuple(degrees[orbit] * sum(min(j, k) for i, j in s if i == orbit)
                     for s in sources)

    unit = (1,) * len(sources)

    def column(t):
        if not t:
            return unit
        return tuple((-q)**sum(dims) for dims in zip(*(dimension(*p) for p in t)))

    return column


def integer_row_basis(vectors):
    """Triangular basis of the same Z-span, using swaps and row additions."""
    rows = [list(v) for v in dict.fromkeys(vectors)]
    width = len(rows[0])
    for j in range(width):
        while True:
            active = [i for i in range(j, len(rows)) if rows[i][j]]
            require(active, f"rank deficiency at column {j}")
            pivot = min(active, key=lambda i: abs(rows[i][j]))
            rows[j], rows[pivot] = rows[pivot], rows[j]
            divisor = rows[j][j]
            has_remainder = False
            for i in range(j + 1, len(rows)):
                if not rows[i][j]:
                    continue
                quotient, remainder = divmod(rows[i][j], divisor)
                if quotient:
                    rows[i] = [a - quotient*b for a, b in zip(rows[i], rows[j])]
                has_remainder |= bool(remainder)
            if not has_remainder:
                break
    require(all(not any(v) for v in rows[width:]), "uneliminated row")
    return rows[:width]


def coordinates(row, basis):
    """Return integer coordinates, or None if row lies outside this lattice."""
    rest = row[:]
    coords = []
    for j, b in enumerate(basis):
        a, rem = divmod(rest[j], b[j])
        if rem:
            return None
        coords.append(a)
        if a:
            rest = [x - a*y for x, y in zip(rest, b)]
    require(not any(rest), "relative coordinates do not reconstruct")
    return coords


def relative_matrix(sub, basis):
    matrix = [coordinates(row, basis) for row in sub]
    require(all(row is not None for row in matrix), "nonintegral relative coordinate")
    return matrix


def centralizer(q, degrees, source):
    blocks = defaultdict(list)
    for orbit, size in source:
        blocks[orbit].append(size)
    order = 1
    for orbit, sizes in blocks.items():
        X = (-q)**degrees[orbit]
        power = sum(min(i, j) for i in sizes for j in sizes)
        for multiplicity in Counter(sizes).values():
            for k in range(1, multiplicity + 1):
                power -= k
                order *= X**k - 1
        order *= X**power
    return abs(order)


def prime_divisors(n):
    p = 2
    while p*p <= n:
        if n % p == 0:
            yield p
            while n % p == 0:
                n //= p
        p += 1
    if n > 1:
        yield n


def rank_modulo(matrix, p):
    rows = [[x % p for x in row] for row in matrix]
    rank = 0
    for j in range(len(rows[0])):
        pivot = next((i for i in range(rank, len(rows)) if rows[i][j]), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        inverse = pow(rows[rank][j], -1, p)
        for i in range(rank + 1, len(rows)):
            if rows[i][j]:
                a = rows[i][j] * inverse % p
                rows[i] = [(x - a*y) % p for x, y in zip(rows[i], rows[rank])]
        rank += 1
    return rank


def check_local_identity(q, degrees, sources, column):
    # Obtain each injection function by subtracting the contributions
    # of the proper quotient types from the actual rank-one/two columns.
    scalars = [i for i, d in enumerate(degrees) if d == 1]
    simple = {i: column(((i, 1),)) for i in scalars}
    lhs = [q*q - 1 - sum(v[k] - 1 for v in simple.values())
           for k in range(len(sources))]
    rhs = [0] * len(sources)
    for i in scalars:
        for k, value in enumerate(column(((i, 2),))):
            rhs[k] += value - simple[i][k]
    for i, j in combinations(scalars, 2):
        for k, value in enumerate(column(((i, 1), (j, 1)))):
            rhs[k] += value - simple[i][k] - simple[j][k] + 1
    for i, d in enumerate(degrees):
        if d == 2:
            for k, value in enumerate(column(((i, 1),))):
                rhs[k] += value - 1
    require(rhs == lhs, "rank-two injection identity failed")


def check(q, r):
    degrees = orbit_degrees(q, 2*r)
    levels = class_types(degrees, 2*r)
    sources = levels[r]
    column = column_function(q, degrees, sources)
    if r == 2:
        check_local_identity(q, degrees, sources, column)
    stable = integer_row_basis(map(column, chain.from_iterable(levels[:r+1])))
    endpoint = integer_row_basis(map(column, levels[2*r]))
    # Both inclusions here concern the actual rank-2r columns.
    relative_matrix(stable, endpoint)
    relative_matrix(endpoint, stable)
    boundary = integer_row_basis(map(column, levels[2*r-1]))
    relative = relative_matrix(boundary, endpoint)
    n = len(sources)
    require(all(not any(row[:j]) for j, row in enumerate(relative)), "nontriangular")
    index = abs(prod(relative[j][j] for j in range(n)))
    coranks = {p: n - rank_modulo(relative, p) for p in prime_divisors(index)}
    require(index == q*q - 1, "unexpected relative index")
    require(all(v == 1 for v in coranks.values()), "quotient is not cyclic")
    # Compare the asserted classes directly in the unsaturated boundary
    # lattice. The signed complement is z_C - (-1)^(r+1) x for each C.
    generator = column(levels[r-1][0])
    require(coordinates([index*b for b in generator], boundary) is not None,
            "quotient order fails to annihilate the proposed generator")
    for p in coranks:
        require(coordinates([(index//p)*b for b in generator], boundary) is None,
                f"the proposed generator misses a factor {p}")
    for t in levels[r-1]:
        difference = [a - b for a, b in zip(column(t), generator)]
        relative_matrix([difference], boundary)
    mass = Fraction(0)
    for i, source in enumerate(sources):
        size = centralizer(q, degrees, source)
        mass += Fraction(1, size)
        difference = [(-1)**r * b for b in generator]
        difference[i] += size
        relative_matrix([difference], boundary)
    require(mass == 1, "centralizers fail the class equation")
    local = f", local identity on {n} classes" if r == 2 else ""
    print(f"q={q} r={r}: source={n}, targets={len(levels[2*r-1])}/{len(levels[2*r])}, "
          f"cyclic order={index}, prime coranks={coranks}, class indicators checked{local}",
          flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--high-rank", action="store_true",
                        help="also check all rank-9 and rank-10 columns for U_5(2)")
    args = parser.parse_args()
    for q in (2, 3, 4, 5):
        check(q, 2)
    if args.high_rank:
        check(2, 5)
