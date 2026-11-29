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
from math import gcd

from flint import fmpz, fmpz_mat, nmod_mat

from weil_columns import class_types, kernel_rows, orbit_degrees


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
