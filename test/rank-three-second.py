"""Compute S_3/L_{3,4} and check the recovery formula (Python 3.10+, no dependencies)."""

import argparse
from collections import Counter
from itertools import chain
from math import gcd, lcm
from pathlib import Path
from runpy import run_path


shared = run_path(str(Path(__file__).with_name("rank-five-q3.py")))
arith = shared["arithmetic"]
require = arith["require"]


def smith(matrix):
    """Diagonalize by invertible integer operations, retaining the source-coordinate change."""
    height, width = len(matrix), len(matrix[0])
    transform = [[int(i == j) for j in range(width)] for i in range(width)]
    diagonal = []
    for i in range(min(height, width)):
        while True:
            entry = min(((abs(matrix[j][k]), j, k) for j in range(i, height)
                         for k in range(i, width) if matrix[j][k]), default=None)
            if entry is None:
                break
            _, j, k = entry
            matrix[i], matrix[j] = matrix[j], matrix[i]
            for row in chain(matrix, transform):
                row[k], row[i] = row[i], row[k]
            if matrix[i][i] < 0:
                matrix[i] = [-x for x in matrix[i]]
            pivot = matrix[i][i]
            for j in range(i + 1, height):
                factor = matrix[j][i] // pivot
                if factor:
                    matrix[j] = [x - factor*y for x, y in zip(matrix[j], matrix[i])]
            for k in range(i + 1, width):
                factor = matrix[i][k] // pivot
                if factor:
                    for row in chain(matrix, transform):
                        row[k] -= factor * row[i]
            if any(row[i] for row in matrix[i+1:]) or any(matrix[i][i+1:]):
                continue
            # If a trailing entry is not divisible, move it to the pivot row
            # and repeat Euclidean division. The next nonzero pivot is smaller.
            bad = next((row for row in matrix[i+1:]
                        if any(x % pivot for x in row[i+1:])), None)
            if bad is not None:
                matrix[i] = [x+y for x, y in zip(matrix[i], bad)]
                continue
            diagonal.append(pivot)
            break
        if len(diagonal) == i:
            break
    for i, row in enumerate(matrix):
        require(all(x == (diagonal[i] if i == j and i < len(diagonal) else 0)
                    for j, x in enumerate(row)), "Smith diagonal reconstruction")
    require(all(b % a == 0 for a, b in zip(diagonal, diagonal[1:])), "Smith divisibility")
    return diagonal, transform


def stable_basis(degrees, levels, column):
    """Check that the low-weight lattice equals the lattice at actual target rank six."""
    stable = arith["integer_row_basis"](map(column, chain.from_iterable(levels[:4])))
    simple = degrees.index(3)
    sample = [t + ((degrees.index(6-j), 1),) for j in range(3) for t in levels[j]]
    sample.extend(t + ((simple, 1),) for t in levels[3])
    sample.append(((simple, 2),))
    require({tuple(sorted(t)) for t in sample} <= set(levels[6]), "rank-six sample")
    endpoint = arith["integer_row_basis"](map(column, sample))
    arith["relative_matrix"](stable, endpoint)
    # The low-weight lattice is invariant under all permutations of equal-degree
    # labels. Each rank-six column is a coordinate permutation of a representative.
    for t in shared["representatives"](levels[6], degrees, set(), 3):
        require(arith["coordinates"](column(t), stable) is not None, "rank-six upper inclusion")
    return stable


def check_recovery_cli(q, sources, degrees, images, factors, orientation):
    """Compare the CLI with orders of explicit sums of normalized indicators in Smith coordinates."""
    cli = Path(__file__).resolve().parent.parent / "tools" / "rank-three-recovery.py"
    recover = run_path(str(cli))["recovery"]
    profiles = [Counter(str(o) for o, _ in source if degrees[o] == 1) for source in sources]
    reference = sources.index(((degrees.index(3), 1),))
    require(images[reference][-1] == orientation, "free reference class")

    def compare(terms):
        coords = [sum(c*images[i][j] for c, i in terms) for j in range(len(factors))]
        expected_order = None if coords[-1] else lcm(
            *(d // gcd(d, v) for d, v in zip(factors[:-1], coords[:-1])))
        free, _, order = recover(q, [(c, profiles[i]) for c, i in terms])
        require((free, order) == (orientation*coords[-1], expected_order),
                f"CLI disagrees with Smith coordinates at q={q} on {terms}")

    for i, row in enumerate(images):
        j = (3*i+1) % len(sources)
        compare([(1, i)])
        compare([(1, i), (-orientation*row[-1], reference)])
        correction = orientation*(row[-1] - 2*images[j][-1])
        compare([(1, i), (-2, j), (-correction, reference)])
    compare([])
    # One regular scalar block per label gives the same nonzero coefficient
    # on all q+1 labels. An artificial zero reference would give a wrong order.
    compare([(1, sources.index(((a, 3),))) for a, d in enumerate(degrees) if d == 1])
    return 3*len(sources)


def check(q, show_classes):
    m, modulus = q*q - 1, q*(q*q - 1)
    degrees = arith["orbit_degrees"](q, 6)
    levels = arith["class_types"](degrees, 6)
    sources = levels[3]
    n = len(sources)
    column = arith["column_function"](q, degrees, sources)
    stable = stable_basis(degrees, levels, column)
    # Every rank-four type is included. Equal *columns* may be removed.
    rows = dict.fromkeys(map(column, levels[4]))
    relative = arith["relative_matrix"](rows, stable)
    diagonal, transform = smith(relative)
    moduli = diagonal + [0] * (n - len(diagonal))
    active = [i for i, d in enumerate(moduli) if d != 1]
    factors = [moduli[i] for i in active]
    require(factors == [modulus]*q + [0], f"computed factors {factors}")

    def image(vector):
        coords = arith["coordinates"](vector, stable)
        require(coords is not None, "outside stable lattice")
        values = [sum(a*v[i] for a, v in zip(coords, transform)) for i in active]
        return tuple(x % d if d else x for x, d in zip(values, factors))

    labels = [i for i, d in enumerate(degrees) if d == 1]
    unit = image(column(((labels[0], 1),)))
    blocks = [image(column(((i, 2),))) for i in labels]
    require(abs(unit[-1]) == 1 and all(v[-1] == 0 for v in blocks), "free coordinates")
    require(all(image(column(((i, 1),))) == unit for i in labels), "simple columns differ")
    require(all(sum(v[j] for v in blocks) % modulus == 0 for j in range(q)), "block sum")
    for prime in arith["prime_divisors"](modulus):
        require(arith["rank_modulo"]([v[:-1] for v in blocks[1:]], prime) == q,
                "blocks do not generate at this prime")

    # The source parametrization uses inverse labels. Functional evaluation
    # at an actual class C uses the normalized indicator of C^{-1}.
    class_images = []
    for i, source in enumerate(sources):
        order = arith["centralizer"](q, degrees, source)
        scalar_values = [(-q)**sum(o == a for o, _ in source) for a in labels]
        coefficients = [(1-s)//(q+1) for s in scalar_values]
        free = 1 - sum(coefficients)
        z = [0]*n
        z[i] = order
        observed = image(z)
        class_images.append(observed)
        for j, d in enumerate(factors):
            value = free*unit[j] + sum(c*v[j] for c, v in zip(coefficients, blocks))
            require(observed[j] == (value % d if d else value), "class recovery formula")
        # Independently evaluate the published lower-bound functionals on z.
        # Label zero represents the identity. Fix it also as the reference b.
        require(sum(scalar_values) == (q+1)*free, "free mean")
        for a in labels[1:]:
            mean = scalar_values[a] - scalar_values[0]
            jordan = order * (int(source == ((a, 3),)) - int(source == ((0, 3),)))
            plane = order * (int(source == ((0, 1), (0, 1), (a, 1))) -
                             int(source == ((0, 1),)*3))
            value, remainder = divmod(mean + plane, q+1)
            residue = coefficients[0] - coefficients[a]
            require(not remainder and (mean + jordan - residue) % q == 0
                    and (value - residue) % m == 0, "class detector correction")
        if show_classes:
            print(f"  inverse orbit/block labels {source}: free {free}, "
                  f"scalar coefficients {coefficients}")
    count = check_recovery_cli(q, sources, degrees, class_images, factors, unit[-1])
    print(f"q={q}: {n} source types, {len(levels[4])} rank-four targets, "
          f"{len(levels[6])} rank-six targets; free rank 1, Smith factors {diagonal[-q:]}; "
          f"recovery verified on all {n} classes; {count} CLI comparisons and 2 edge cases",
          flush=True)
    return count


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("q", nargs="*", type=int, help="field sizes from 2, 3, 4, 5")
    parser.add_argument("--classes", action="store_true", help="print all normalized class images")
    args = parser.parse_args()
    field_sizes = args.q or (2, 3, 4, 5)
    total = 0
    for q in field_sizes:
        if q not in (2, 3, 4, 5):
            parser.error("supported field sizes are 2, 3, 4 and 5")
        total += check(q, args.classes)
    print(f"CLI against Smith: {total} class and signed-combination cases, "
          f"{2*len(field_sizes)} empty-sum and common-shift cases")
