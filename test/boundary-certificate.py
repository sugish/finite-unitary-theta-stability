# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Compute an integral boundary obstruction using only ranks up to r.

Run from the repository root, for instance:
    uv run test/boundary-certificate.py 2 3 4 5 6

The rows use Hall injection counts, independently of the full Weil matrices.
"""

import argparse
from functools import cache
from math import prod

from flint import fmpz_mat


def orbit_degrees(rank):
    """Count orbits of x -> x^(-2) from the fixed points of its powers."""
    counts = {}
    for degree in range(1, rank + 1):
        old = sum(d * n for d, n in counts.items() if degree % d == 0)
        count, remainder = divmod(abs((-2) ** degree - 1) - old, degree)
        assert remainder == 0
        counts[degree] = count
    return [degree for degree, count in counts.items() for _ in range(count)]


@cache
def partitions(size, cap):
    if size == 0:
        return [()]
    return [
        (first,) + rest
        for first in range(1, min(size, cap) + 1)
        for rest in partitions(size - first, first)
    ]


def wall_types(degrees, rank):
    layers = [[] for _ in range(rank + 1)]

    def extend(orbit, left, pieces):
        if orbit == len(degrees):
            layers[rank - left].append(pieces)
            return
        degree = degrees[orbit]
        for size in range(left // degree + 1):
            for part in partitions(size, size):
                extend(orbit + 1, left - degree * size, pieces + (part,))

    extend(0, rank, ())
    return layers


@cache
def local_injections(source, target, q):
    """Count maps injecting modules of the indicated primary partitions.

    On socles the map must be injective and respect the filtration by
    heights. In descending order of source block sizes j, the available
    target space has dimension target'_j and the chosen part already spans
    a space of dimension source'_(j+1). Each socle choice has
    q^(dim Hom - dim allowed socle maps) lifts.
    """
    if not source:
        return 1
    if any(i >= len(target) or a > target[i] for i, a in enumerate(source)):
        return 0
    lift_dimension = sum(min(a, b) for a in source for b in target)
    socle_choices = 1
    chosen = 0
    for length in sorted(set(source), reverse=True):
        blocks = source.count(length)
        available = sum(b >= length for b in target)
        lift_dimension -= blocks * available
        socle_choices *= prod(q**available - q**i for i in range(chosen, chosen + blocks))
        chosen += blocks
    return q**lift_dimension * socle_choices


def boundary_obstruction(rank):
    degrees = orbit_degrees(rank)
    layers = wall_types(degrees, rank)
    full = layers[-1]
    rows = []
    for weight, layer in enumerate(layers):
        for source in layer:
            values = [
                prod(
                    local_injections(a, b, (-2) ** degree)
                    for a, b, degree in zip(source, target, degrees)
                    if a
                )
                for target in full
            ]
            # d(I_tau) is +1 at weight r-1 and -1 at r. For a Weil column
            # at rank 2r-1 the two ranks of subobjects are complementary.
            obstruction = int(weight == rank - 1) - int(weight == rank)
            rows.append(values + [obstruction])
    # In row HNF the first s columns record the evaluations on the s source
    # classes. The rows vanishing in those s columns are exactly the rows
    # producing relations after evaluation. Their last entries generate
    # the image under d of the integral relation module.
    basis = fmpz_mat(rows).hnf()
    s = len(full)
    assert all(basis[j, j] != 0 for j in range(s))
    assert all(
        basis[i, j] == 0
        for i in range(s + 1, len(rows))
        for j in range(s + 1)
    )
    assert all(basis[s, j] == 0 for j in range(s))
    return int(basis[s, s])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ranks", type=int, nargs="+", choices=range(2, 8))
    for rank in parser.parse_args().ranks:
        print(f"r={rank}: positive generator of d(relations) = {boundary_obstruction(rank)}", flush=True)
