"""Exact indices from the Weil columns in conjugacy-class coordinates.

Run: uv run tools/boundary-index.py
For the larger rank-six computation, run: uv run tools/boundary-index.py 6
"""
# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint==0.9.0"]
# ///

import argparse
from collections import Counter
from functools import cache
from math import gcd

from flint import fmpz, fmpz_mat, nmod_mat


def orbit_degrees(bound):
    # The number of points fixed by x -> x^((-2)^d) in the cyclic group
    # of odd-order roots of unity is |(-2)^d - 1|.
    degrees = []
    for d in range(1, bound + 1):
        fixed = abs((-2) ** d - 1)
        proper = sum(e for e in degrees if d % e == 0)
        count, remainder = divmod(fixed - proper, d)
        assert not remainder
        degrees.extend([d] * count)
    return degrees


@cache
def partitions(n, max_part):
    if not n:
        return ((),)
    return tuple((i,) + tail for i in range(1, min(n, max_part) + 1)
                 for tail in partitions(n - i, i))


def class_types(degrees, bound):
    types = [[] for _ in range(bound + 1)]

    def extend(first, weight, parts):
        types[weight].append(parts)
        for orbit in range(first, len(degrees)):
            degree = degrees[orbit]
            if weight + degree > bound:
                break
            for size in range(1, (bound - weight) // degree + 1):
                for partition in partitions(size, size):
                    extend(orbit + 1, weight + degree * size,
                           parts + ((orbit, partition),))

    extend(0, 0, ())
    return types


def kernel_rows(types, sources, degrees):
    # Label source coordinates by the inverse orbit; this fixed permutation
    # of the source classes does not affect either lattice index.
    @cache
    def contribution(orbit, partition):
        return [degrees[orbit] * sum(min(a, b) for a in partition
                                      for b in source.get(orbit, ()))
                for source in sources]

    rows = []
    for parts in types:
        fixed = [0] * len(sources)
        for orbit, partition in parts:
            fixed = [a + b for a, b in zip(fixed, contribution(orbit, partition))]
        rows.append(tuple((-2) ** d for d in fixed))
    return list(dict.fromkeys(rows))


def pivot_columns(echelon, rank):
    first = 0
    for i in range(rank):
        while not echelon[i, first]:
            first += 1
        yield first
        first += 1


def annihilator(rows):
    # A full-rank square row minor M supplies an exact ambient annihilator:
    # if D clears all denominators of M^{-1}, D Z^n is in the row lattice.
    # GCDs of two such D are still annihilators. The auxiliary prime only
    # selects the rows; the inverse and denominator are computed over Q.
    def minor_denominator(candidates):
        matrix = fmpz_mat(candidates)
        reduced, rank = nmod_mat(matrix.transpose(), 1009).rref()
        if rank != matrix.ncols():
            raise ArithmeticError("row rank was deficient modulo 1009")
        selected = [candidates[i] for i in pivot_columns(reduced, rank)]
        return int(fmpz_mat(selected).inv().numer_denom()[1])

    return gcd(minor_denominator(rows), minor_denominator(rows[::-1]))


def local_smith_exponent(matrix, prime, max_layers):
    # Each mod-p RREF gives explicit free coordinates that can simultaneously
    # be divided by p after unimodular column additions. This contributes
    # one to the p-adic index exponent for each free coordinate.
    width = matrix.ncols()
    exponent = 0
    for layer in range(max_layers + 1):
        reduced, rank = nmod_mat(matrix, prime).rref()
        if rank == width:
            return exponent
        if layer == max_layers:
            raise ArithmeticError("the proven annihilator failed to kill the quotient")
        exponent += width - rank
        pivots = list(pivot_columns(reduced, rank))
        pivot_set = set(pivots)
        transform = fmpz_mat(width, width)
        for j in range(width):
            if j in pivot_set:
                transform[j, j] = prime
            else:
                transform[j, j] = 1
                for i, pivot in enumerate(pivots):
                    transform[pivot, j] = -int(reduced[i, j])
        matrix = (matrix * transform) / prime


def absolute_index(rows):
    primes = fmpz(annihilator(rows)).factor()
    matrix = fmpz_mat(rows)
    return Counter({int(p): local_smith_exponent(matrix, int(p), int(order))
                    for p, order in primes})


def boundary_index(rank):
    target = 2 * rank - 1
    degrees = orbit_degrees(target)
    classes = class_types(degrees, target)
    sources = [dict(parts) for parts in classes[rank]]
    small_rows = kernel_rows([t for level in classes[:rank + 1] for t in level],
                             sources, degrees)
    boundary_rows = kernel_rows(classes[target], sources, degrees)
    # Finite determination identifies the span in ranks <= r with the stable
    # lattice. Both absolute indices are computed, not assumed from a formula.
    stable = absolute_index(small_rows)
    boundary = absolute_index(boundary_rows)
    quotient = 1
    for prime in stable.keys() | boundary.keys():
        diff = boundary[prime] - stable[prime]
        assert diff >= 0
        quotient *= prime ** diff
    return len(sources), len(classes[target]), quotient


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ranks", nargs="*", type=int, choices=range(2, 7))
    args = parser.parse_args()
    for r in args.ranks or range(2, 6):
        source_count, target_count, index = boundary_index(r)
        print(f"r={r} classes={source_count} target_classes={target_count} "
              f"index={index}", flush=True)
