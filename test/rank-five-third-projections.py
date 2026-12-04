"""Certified subquotients of the third boundary of U_5(q), for q=4 and 5."""

import argparse
from collections import Counter, defaultdict
from itertools import combinations, groupby
from math import gcd, lcm
from pathlib import Path
from runpy import run_path


third = run_path(str(Path(__file__).with_name("rank-five-third.py")))
arith = third["arith"]
require = arith["require"]
representatives = third["representatives"]


def profile(t, degrees, marked):
    return tuple(sorted((degrees[o], marked.get(o, -1), tuple(k for _, k in parts))
                        for o, parts in groupby(t, key=lambda part: part[0])))


def generator_classes(q, degrees, levels, column):
    """Represent each normalized indicator used here by genuine low-weight columns."""
    p, r, f = ((degrees.index(d), 1) for d in (3, 4, 5))
    scalars = [a for a, d in enumerate(degrees) if d == 1]
    types = [(f,)] + [tuple(sorted((r, (a, 1)))) for a in scalars]
    types.extend(tuple(sorted((p,) + mu)) for mu in levels[2])
    sources = levels[5]
    sizes = [arith["centralizer"](q, degrees, t) for t in types]
    # The chosen support contains a single degree-five orbit, or a
    # degree-four/three orbit with complement of weight one/two. Compute
    # the top injection from columns, then check the actual signed value.
    for t, size in zip(types, sizes):
        long = next(part for part in t if degrees[part[0]] >= 3)
        small = tuple(part for part in t if part != long)
        injection = [1] * len(sources)
        if small:
            injection = [v-1 for v in column(small)]
        if sum(degrees[o]*k for o, k in small) == 2:
            for a, count in Counter(o for o, _ in small if degrees[o] == 1).items():
                beta = (1-(-q)**count)//(q+1)
                injection = [v-beta*(w-1) for v, w in zip(injection, column(((a, 1),)))]
        values = [(1-v)*w for v, w in zip(column((long,)), injection)]
        pos = sources.index(t)
        require(values[pos] == size and sum(map(bool, values)) == 1, "top indicator expansion")
    # Products of the factors above are columns on their direct sums of
    # weight at most five. These lie in the actual rank-ten lattice by the
    # stable-lattice theorem (or by padding with a simple orbit).
    return types, sizes, (p,)


def projected_maps(q, degrees, levels, column, generators, sizes, simple, labels, length):
    """Use every conjugate of a fixed set of one or two distinguished labels."""
    fixed = labels[:length]
    marked = dict(zip(fixed, fixed))
    groups = defaultdict(list)
    for i, t in enumerate(levels[5]):
        groups[profile(t, degrees, marked)].append(i)
    position = {sig: i for i, sig in enumerate(groups)}

    def project(t):
        values = column(t)
        return tuple(sum(values[i] for i in indices) for indices in groups.values())

    fixed_set = set(fixed)
    low = [t for j in range(6) for t in representatives(levels[j], degrees, fixed_set, 5)]
    stable = arith["integer_row_basis"](map(project, low))

    def coords(v):
        result = arith["coordinates"](v, stable)
        require(result is not None, "outside projected low-weight span")
        return result

    all_targets = representatives(levels[7], degrees, fixed_set, 5)
    # Build an efficient candidate from genuine rank-seven columns.
    seed = [t + ((degrees.index(7-j), 1),) for j in (0, 1)
            for t in representatives(levels[j], degrees, fixed_set, 5)]
    for degree in (5, 4, 3, 2):
        label = degrees.index(degree)
        for size in range(1, 7//degree+1):
            lower = representatives(levels[7-degree*size], degrees, fixed_set | {label}, 5)
            seed.extend(t + ((label, size),) for t in lower)
    require({tuple(sorted(t)) for t in seed} <= set(levels[7]), "invalid projected seed")
    rows, pivots = third["echelon"]((coords(project(t)) for t in seed), len(stable))
    factors, image, contains = third["quotient"](rows, pivots, len(stable))
    # The orbit-sum projection is unchanged by relabelling any unmarked
    # labels of the same degree. Thus every rank-seven column is covered.
    for t in all_targets:
        require(contains(coords(project(t))), "incomplete projected boundary")
    print(f"  fixing {length} label(s) of degree {degrees[fixed[0]]}: {len(stable)} source "
          f"orbits, {len(seed)} seed types, {len(all_targets)} boundary representatives; "
          f"projected Smith factors {list(factors)}", flush=True)
    require(all(factors), "unexpected free projected coordinate")

    simple_image = image(coords(project(simple)))
    cache = {}
    for chosen in combinations(labels, length):
        rename = dict(zip(chosen, fixed))
        images = []
        for t, size in zip(generators, sizes):
            i = position[profile(t, degrees, rename)]
            key = (i, size)
            if key not in cache:
                v = [0]*len(stable)
                v[i] = size
                cache[key] = image(coords(v))
            images.append(cache[key])
        images.append(simple_image)
        yield from zip(factors, zip(*images))


def impose_congruence(kernel, modulus, column):
    """Intersect an integer lattice with the kernel of one modular coordinate."""
    n = len(kernel)
    values = [sum(x*y for x, y in zip(row, column)) % modulus for row in kernel]
    i = next((i for i, v in enumerate(values) if v), None)
    if i is None:
        return kernel
    for j in range(n):
        if j == i:
            continue
        while values[j]:
            a, remainder = divmod(values[i], values[j])
            kernel[i], kernel[j] = kernel[j], [x-a*y for x, y in zip(kernel[i], kernel[j])]
            values[i], values[j] = values[j], remainder
    scale = modulus//gcd(modulus, values[i])
    kernel[i] = [scale*x for x in kernel[i]]
    return third["echelon"](kernel, n)[0]


def check(q, check_classes=False):
    degrees = arith["orbit_degrees"](q, 7)
    levels = arith["class_types"](degrees, 7)
    column = arith["column_function"](q, degrees, levels[5])
    gen, sizes, simple = generator_classes(q, degrees, levels, column)
    n = len(gen)+1
    class_shapes = defaultdict(list)
    if check_classes:
        for source in levels[5]:
            class_shapes[profile(source, degrees, {})].append(source)
    probes = [group[0] for group in class_shapes.values()]
    probe_sizes = [arith["centralizer"](q, degrees, t) for t in probes]
    orders = [1]*len(probes)
    kernel = [[int(i == j) for i in range(n)] for j in range(n)]
    print(f"U_5({q}): {len(levels[5])} source classes, {len(levels[7])} actual boundary targets")
    for degree, length in ((2, 1), (1, 2)):
        labels = [a for a, d in enumerate(degrees) if d == degree]
        for modulus, col in projected_maps(q, degrees, levels, column, gen + probes,
                                           sizes + probe_sizes, simple,
                                           labels, length):
            # The last entry belongs to the shared simple-column witness.
            kernel = impose_congruence(kernel, modulus, col[:len(gen)] + (col[-1],))
            for j, v in enumerate(col[len(gen):-1]):
                orders[j] = lcm(orders[j], modulus//gcd(v, modulus))
    # The chosen elements of the actual stable lattice generate a subgroup
    # of the joint image, presented by exactly this congruence kernel.
    rows, pivots = third["echelon"](kernel, n)
    factors, _, _ = third["quotient"](rows, pivots, n)
    m = q*q-1
    expected = [q*m] + [q*q*m]*((q+1)**2-2) + [q*q*m*(q**4-1)]
    require(list(factors) == expected, f"unexpected subquotient factors {factors}")
    print(f"  subgroup of joint image: {factors[0]}, {factors[1]} repeated {len(factors)-2} "
          f"times, {factors[-1]}", flush=True)
    if check_classes:
        histogram = Counter()
        for order, group in zip(orders, class_shapes.values()):
            histogram[order] += len(group)
        expected_orders = ({12240: 75, 15300: 204, 20400: 930, 61200: 726} if q == 4 else
                           {74880: 624, 124800: 1674, 374400: 2790})
        require(histogram == expected_orders, f"joint-image class orders {histogram}")
        print(f"  individual orders in the joint image: {dict(sorted(histogram.items()))}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("q", nargs="*", type=int, help="field sizes from 4, 5")
    parser.add_argument("--classes", action="store_true",
                        help="check single-class orders for every inverse label")
    args = parser.parse_args()
    for field in args.q or (4, 5):
        if field not in (4, 5):
            parser.error("supported field sizes are 4 and 5")
        check(field, args.classes)
