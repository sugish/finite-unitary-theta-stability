"""Compute the second boundary of U_4(q) from its Weil columns for q=2,3,4."""

import argparse
from collections import Counter
from fractions import Fraction
from itertools import chain
from math import prod
from pathlib import Path
from runpy import run_path


shared = run_path(str(Path(__file__).with_name("rank-five-q3.py")))
arith = shared["arithmetic"]
require = arith["require"]
basis = arith["integer_row_basis"]
relative = arith["relative_matrix"]
coordinates = arith["coordinates"]


def sample_basis(sample, targets, column):
    require({tuple(sorted(t)) for t in sample} <= set(targets), "invalid target type")
    return basis(map(column, sample))


def check_span(targets, degrees, fixed, column, rows):
    reps = shared["representatives"](targets, degrees, fixed, 4)
    for t in reps:
        require(coordinates(column(t), rows) is not None, f"unrepresented target: {t}")
    return len(reps)


def stable_basis(levels, degrees, column):
    stable = basis(map(column, chain.from_iterable(levels[:5])))
    f = degrees.index(4)
    sample = [t + ((degrees.index(8-j), 1),) for j in range(4) for t in levels[j]]
    sample.extend(t + ((f, 1),) for t in levels[4])
    sample.append(((f, 2),))
    # Every row of the low-weight lattice lies in the actual target span.
    relative(stable, sample_basis(sample, levels[8], column))
    # Its generators are closed under every equal-degree relabelling. The
    # representatives therefore suffice for the reverse inclusion.
    count = check_span(levels[8], degrees, set(), column, stable)
    return stable, count


def boundary_basis(q, levels, degrees, column):
    if q == 2:
        # There is no orbit of degree two at q=2.
        return basis(map(column, levels[6])), len(levels[6])
    h, g, f = (degrees.index(d) for d in (2, 3, 4))
    sample = [t + ((degrees.index(6-j), 1),) for j in range(2) for t in levels[j]]
    for o, size, remaining in ((f, 1, 2), (g, 1, 3), (h, 1, 4),
                               (h, 2, 2), (h, 3, 0), (g, 2, 0)):
        sample.extend(t + ((o, size),) for t in levels[remaining])
    rows = sample_basis(sample, levels[6], column)
    # The sample columns are invariant as a set under permutations of the
    # equal-degree labels fixing f,g,h. Its degree-five/six padding blocks
    # are invisible against every source. For each of the six other families
    # the undistinguished component ranges over an entire target level.
    return rows, check_span(levels[6], degrees, {h, g, f}, column, rows)


def check_cli(q, sources, labels, sizes, boundary, x, blocks, rank=4):
    """Check the CLI coordinates and prove minimality of its multiplier in the actual lattice."""
    cli = Path(__file__).resolve().parent.parent / "tools" / "second-boundary-recovery.py"
    recovery = run_path(str(cli))["recovery"]
    profiles = [Counter(str(o) for o, _ in source if o in labels) for source in sources]

    def compare(terms):
        value, scalar, order = recovery(q, [(v, profiles[i]) for v, i in terms], rank=rank)
        require(order is not None and order >= 1, f"invalid rank-{rank} order at {terms}")
        indicator = [0]*len(sources)
        for v, i in terms:
            indicator[i] += v*sizes[i]
        # The overall sign depends on the source rank. Membership also allows
        # a common shift of all scalar coefficients.
        beta = [scalar.get(str(a), 0) for a in labels]
        residue = [z + (-1)**rank * (value*u + sum(v*y for v, y in zip(beta, ys)))
                   for z, u, ys in zip(indicator, x, zip(*blocks))]
        require(coordinates(residue, boundary) is not None, f"CLI coordinates at {terms}")
        require(coordinates([order*z for z in indicator], boundary) is not None,
                f"CLI multiplier fails at {terms}")
        for p in arith["prime_divisors"](order):
            require(coordinates([(order//p)*z for z in indicator], boundary) is None,
                    f"CLI multiplier is not minimal at {terms} for prime {p}")

    for i in range(len(sources)):
        compare([(1, i)])
    regular = [sources.index(((a, rank),)) for a in labels]
    compare([])
    compare([(1, i) for i in regular])
    compare([(2, regular[0]), (-2, regular[-1])])
    if rank >= 5:
        # The two coprime scalings isolate the characteristic and
        # prime-to-characteristic parts of the same signed difference.
        m = q*q-1
        for k in (m, q*q):
            compare([(k, regular[0]), (-k, regular[-1])])
        nonscalar = next(i for i, profile in enumerate(profiles) if not profile)
        compare([(1, nonscalar), (m, regular[0]), (-m, regular[-1])])


def check(q, show_classes):
    degrees = arith["orbit_degrees"](q, 8)
    levels = arith["class_types"](degrees, 8)
    sources = levels[4]
    labels = [a for a, d in enumerate(degrees) if d == 1]
    column = arith["column_function"](q, degrees, sources)
    stable, endpoint_count = stable_basis(levels, degrees, column)
    boundary, boundary_count = boundary_basis(q, levels, degrees, column)
    matrix = relative(boundary, stable)
    require(all(not any(row[:i]) for i, row in enumerate(matrix)), "nontriangular")
    index = abs(prod(row[i] for i, row in enumerate(matrix)))

    def zero(row, why):
        require(coordinates(row, boundary) is not None, why)

    x = column(levels[2][0])
    blocks = [column(((a, 3),)) for a in labels]
    for t in levels[2]:
        zero([u-v for u, v in zip(column(t), x)], "weight-two columns differ")
    zero(list(map(sum, zip(*blocks))), "sum of the regular scalar blocks")
    generators = [x, *blocks[1:]]
    span = basis(map(tuple, chain(boundary, generators)))
    relative(stable, span)
    modulus = q*q*(q*q-1)
    for row in generators:
        zero([modulus*v for v in row], "claimed exponent fails on generator")
    # The chosen generators span and are killed by D. Equality of the
    # computed relative index with D^(q+1) proves there are no further
    # relations and identifies the Smith factors without a dense Smith form.
    require(index == modulus**len(generators), f"unexpected index {index}")

    mass = Fraction(0)
    sizes = []
    for i, source in enumerate(sources):
        size = arith["centralizer"](q, degrees, source)
        sizes.append(size)
        mass += Fraction(1, size)
        beta = [(1 - (-q)**sum(o == a for o, _ in source))//(q+1) for a in labels]
        weight = sum(beta)-1
        # The source labels in column_function are the inverse orbit labels.
        # Subtract the proposed class from |C_G(g)| times the unit row at g.
        difference = [sum(b*y for b, y in zip(beta, ys))-weight*u
                      for u, ys in zip(x, zip(*blocks))]
        difference[i] += size
        zero(difference, f"normalized indicator formula at {source}")
        if show_classes:
            coords = [weight, *(beta[0]-v for v in beta[1:])]
            print(f"  inverse orbit/block labels {source}: {[v % modulus for v in coords]}")
    require(mass == 1, "centralizers fail the class equation")
    check_cli(q, sources, labels, sizes, boundary, x, blocks)
    print(f"q={q}: {len(sources)} source classes, {len(levels[6])}/{len(levels[8])} "
          f"targets at ranks 6/8, {boundary_count}/{endpoint_count} membership checks; "
          f"index {index}, Smith factors {[modulus]*len(generators)}; "
          f"all {len(sources)} normalized indicators verified; CLI coordinates and least "
          f"multipliers checked on {len(sources)} classes and 3 integral combinations", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("q", nargs="*", type=int, help="field sizes from 2, 3, 4")
    parser.add_argument("--classes", action="store_true", help="print all natural coordinates")
    args = parser.parse_args()
    for q in args.q or (2, 3, 4):
        if q not in (2, 3, 4):
            parser.error("supported field sizes are 2, 3 and 4")
        check(q, args.classes)
