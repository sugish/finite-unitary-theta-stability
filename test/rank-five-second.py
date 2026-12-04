"""Compute the second boundary of U_5(2), U_5(3), and optionally U_6(2) or U_7(2)."""

import argparse
from fractions import Fraction
from itertools import chain
from math import prod
from pathlib import Path
from runpy import run_path


shared = run_path(str(Path(__file__).with_name("rank-four-second.py")))
arith = shared["arith"]
sample_basis = shared["sample_basis"]
representatives = shared["shared"]["representatives"]
basis = arith["integer_row_basis"]
coordinates = arith["coordinates"]
relative = arith["relative_matrix"]
require = arith["require"]


def actual_lattices(levels, degrees, r, column):
    n = 2*r-2
    f, g, h = (degrees.index(d) for d in (r, r-1, r-2))
    stable = basis(map(column, chain.from_iterable(levels[:r+1])))
    endpoint = [t + ((degrees.index(2*r-j), 1),) for j in range(r) for t in levels[j]]
    endpoint.extend(t + ((f, 1),) for t in levels[r])
    endpoint.append(((f, 2),))
    relative(stable, sample_basis(endpoint, levels[2*r], column))

    sample = [t + ((degrees.index(n-j), 1),) for j in range(r-2) for t in levels[j]]
    for label, size, remaining in ((f, 1, r-2), (g, 1, r-1), (h, 1, r),
                                    (h, 2, 2), (g, 2, 0)):
        sample.extend(t + ((label, size),) for t in levels[remaining])
    boundary = sample_basis(sample, levels[n], column)

    for target_rank, rows, fixed in ((2*r, stable, set()), (n, boundary, {f, g, h})):
        # All low-weight types are included in stable. The boundary families
        # range over complete target levels. Their padding labels beyond r
        # are invisible on the source. Thus the corresponding spans are
        # invariant under the equal-degree permutations fixing 'fixed'.
        reps = representatives(levels[target_rank], degrees, fixed, r)
        for t in reps:
            require(coordinates(column(t), rows) is not None, f"target outside span: {t}")
        print(f"  rank {target_rank}: {len(levels[target_rank])} actual targets, "
              f"{len(reps)} representative membership checks", flush=True)
    return stable, boundary


def additive_order(row, boundary, index):
    order = index
    for p in arith["prime_divisors"](index):
        while order % p == 0:
            multiple = [(order//p)*v for v in row]
            if coordinates(multiple, boundary) is None:
                break
            order //= p
    return order


def check(q, r, expected_orders):
    print(f"U_{r}({q})", flush=True)
    degrees = arith["orbit_degrees"](q, 2*r)
    levels = arith["class_types"](degrees, 2*r)
    sources = levels[r]
    labels = [a for a, d in enumerate(degrees) if d == 1]
    column = arith["column_function"](q, degrees, sources)
    stable, boundary = actual_lattices(levels, degrees, r, column)
    matrix = relative(boundary, stable)
    require(all(not any(row[:i]) for i, row in enumerate(matrix)), "nontriangular")
    index = abs(prod(row[i] for i, row in enumerate(matrix)))

    def zero(row, why):
        require(coordinates(row, boundary) is not None, why)

    x = column(levels[r-2][0])
    blocks = [column(((a, r-1),)) for a in labels]
    for target in levels[r-2]:
        zero([v-u for v, u in zip(column(target), x)], "weight-(r-2) columns differ")
    zero(list(map(sum, zip(*blocks))), "regular blocks do not sum to zero")
    generators = [x, *blocks[1:]]
    relative(stable, basis(map(tuple, chain(boundary, generators))))
    orders = [additive_order(row, boundary, index) for row in generators]
    # Their orders are computed inside the actual boundary lattice. The
    # product equals the index, so the generators give a direct sum.
    require(prod(orders) == index, f"additional generator relation at {q=}, {r=}")
    require(orders == expected_orders, f"unexpected orders {orders}")

    mass = Fraction(0)
    sizes = []
    for i, source in enumerate(sources):
        centralizer = arith["centralizer"](q, degrees, source)
        sizes.append(centralizer)
        mass += Fraction(1, centralizer)
        beta = [(1-(-q)**sum(o == a for o, _ in source))//(q+1) for a in labels]
        k = 1-sum(beta)
        # The proposed image is (-1)^(r+1) times (K x + sum beta_a y_a).
        # The column function uses the inverse labels on the source.
        residue = [(-1)**r * (k*u + sum(b*y for b, y in zip(beta, ys)))
                   for u, ys in zip(x, zip(*blocks))]
        residue[i] += centralizer
        zero(residue, f"normalized indicator at {source}")
    require(mass == 1, "centralizers fail the class equation")
    shared["check_cli"](q, sources, labels, sizes, boundary, x, blocks, rank=r)
    print(f"  relative index {index}, Smith factors {orders}; "
          f"all {len(sources)} normalized indicators verified; CLI coordinates and least "
          f"multipliers checked on {len(sources)} classes and six combinations", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("q", nargs="*", type=int, help="rank-five field sizes from 2, 3")
    parser.add_argument("--rank-six", action="store_true", help="also check U_6(2)")
    parser.add_argument("--rank-seven", action="store_true", help="also check U_7(2)")
    args = parser.parse_args()
    for q in args.q or (2, 3):
        if q not in (2, 3):
            parser.error("rank-five computations support q=2 and q=3")
        m = q*q-1
        check(q, 5, [m] + [q*q*m]*q)
    if args.rank_six:
        check(2, 6, [3, 6, 6])
    if args.rank_seven:
        check(2, 7, [3, 6, 6])
