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


def generator_classes(q, degrees, levels, column, rank=5):
    """Represent each normalized indicator used here by genuine low-weight columns."""
    p, r, f = ((degrees.index(d), 1) for d in range(rank-2, rank+1))
    scalars = [a for a, d in enumerate(degrees) if d == 1]
    types = [(f,)] + [tuple(sorted((r, (a, 1)))) for a in scalars]
    types.extend(tuple(sorted((p,) + mu)) for mu in levels[2])
    sources = levels[rank]
    sizes = [arith["centralizer"](q, degrees, t) for t in types]
    # The chosen support contains one long orbit and a complement
    # of weight zero, one or two. Compute
    # the top injection from columns, then check the actual signed value.
    for t, size in zip(types, sizes):
        long = next(part for part in t if degrees[part[0]] >= rank-2)
        small = tuple(part for part in t if part != long)
        injection = [1] * len(sources)
        if small:
            injection = [v-1 for v in column(small)]
        if sum(degrees[o]*k for o, k in small) == 2:
            for a, count in Counter(o for o, _ in small if degrees[o] == 1).items():
                beta = (1-(-q)**count)//(q+1)
                injection = [v-beta*(w-1) for v, w in zip(injection, column(((a, 1),)))]
        values = [(-1)**rank*(v-1)*w for v, w in zip(column((long,)), injection)]
        pos = sources.index(t)
        require(values[pos] == size and sum(map(bool, values)) == 1, "top indicator expansion")
    # Products of the factors above are columns on their direct sums of
    # weight at most rank. These lie in the actual stable lattice by the
    # stable-lattice theorem (or by padding with a simple orbit).
    return types, sizes, (p,)


def bounded_basis(vectors, diagonal):
    """Integer row basis after adjoining the positive diagonal generators."""
    width = len(diagonal)
    pending = [list(row) for row in dict.fromkeys(tuple(v % d for v, d in zip(row, diagonal))
                                                  for row in vectors)]
    basis = []
    for k, d in enumerate(diagonal):
        # Reducing future entries modulo their diagonal generators bounds
        # coefficients while preserving the integral span at every step.
        pivot = [0]*width
        pivot[k] = d
        active = [row for row in pending if row[k]]
        pending = [row for row in pending if not row[k]]
        active.append(pivot)
        while len(active) > 1:
            best = min(range(len(active)), key=lambda i: active[i][k])
            pivot = active.pop(best)
            tail = [(i, v) for i, v in enumerate(pivot[k+1:], k+1) if v]
            remainders = [pivot]
            for row in active:
                multiple, row[k] = divmod(row[k], pivot[k])
                if multiple:
                    for i, value in tail:
                        row[i] = (row[i]-multiple*value) % diagonal[i]
                if row[k]:
                    remainders.append(row)
                elif any(row[k+1:]):
                    pending.append(row)
            active = remainders
        basis.append(active[0])
    # Eliminate entries above unit pivots, as required by quotient().
    for i, row in enumerate(basis):
        tail = [(j, v) for j, v in enumerate(row[i:], i) if v]
        for earlier in basis[:i]:
            multiple = earlier[i]//row[i]
            if multiple:
                for j, value in tail:
                    earlier[j] -= multiple*value
    return basis


def projected_maps(q, degrees, levels, column, generators, sizes, simple, labels, length,
                   rank=5, exponent=None, extra_labels=()):
    """Use every conjugate of a fixed set of one or two distinguished labels."""
    fixed = labels[:length] + list(extra_labels[:1])
    marked = dict(zip(fixed, fixed))
    groups = defaultdict(list)
    boundary = 2*rank-3
    for i, t in enumerate(levels[rank]):
        groups[profile(t, degrees, marked)].append(i)
    position = {sig: i for i, sig in enumerate(groups)}

    def project(t):
        values = column(t)
        return tuple(sum(values[i] for i in indices) for indices in groups.values())

    fixed_set = set(fixed)
    low = [t for j in range(rank+1) for t in representatives(levels[j], degrees, fixed_set, rank)]
    if exponent is None:
        stable = arith["integer_row_basis"](map(project, low))
    else:
        # Each listed diagonal is the projection of a stable normalized
        # inverse-class indicator, so adjoining it preserves the lattice.
        diag = [arith["centralizer"](q, degrees, levels[rank][indices[0]])
                for indices in groups.values()]
        stable = bounded_basis(map(project, low), diag)
    sparse = [[(j, n) for j, n in enumerate(row[i:], i) if n] for i, row in enumerate(stable)]

    def coords(v):
        rest, result = list(v), []
        for i, row in enumerate(sparse):
            multiple, remainder = divmod(rest[i], stable[i][i])
            require(not remainder, "outside projected low-weight span")
            result.append(multiple)
            if multiple:
                for j, n in row:
                    rest[j] -= multiple*n
        require(not any(rest), "projected coordinates do not reconstruct the input")
        return result

    all_targets = representatives(levels[boundary], degrees, fixed_set, rank)
    # Build a candidate from genuine boundary columns.
    seed = [t + ((degrees.index(boundary-j), 1),) for j in range(rank-3)
            for t in representatives(levels[j], degrees, fixed_set, rank)]
    for degree in range(rank, rank-4, -1):
        label = degrees.index(degree)
        for size in range(1, boundary//degree+1):
            lower = representatives(levels[boundary-degree*size], degrees, fixed_set | {label}, rank)
            seed.extend(t + ((label, size),) for t in lower)
    require({tuple(sorted(t)) for t in seed} <= set(levels[boundary]), "invalid projected seed")
    vectors = (coords(project(t)) for t in seed)
    if exponent is None:
        rows, pivots = third["echelon"](vectors, len(stable))
    else:
        # Any quotient may be reduced modulo a chosen positive exponent.
        # This provides a lower bound regardless of the unknown true one.
        rows, pivots = bounded_basis(vectors, [exponent]*len(stable)), range(len(stable))
    factors, image, contains = third["quotient"](rows, pivots, len(stable))
    # The orbit-sum projection is unchanged by relabelling any unmarked
    # labels of the same degree. Thus every boundary column is covered.
    for t in all_targets:
        require(contains(coords(project(t))), "incomplete projected boundary")
    fixed_degrees = [degrees[label] for label in fixed]
    print(f"  fixing orbit degrees {fixed_degrees}: {len(stable)} source "
          f"orbits, {len(seed)} seed types, {len(all_targets)} boundary representatives; "
          f"projected Smith factors {list(factors)}"
          + (f" modulo {exponent}" if exponent else ""), flush=True)
    require(all(factors), "unexpected free projected coordinate")

    simple_image = image(coords(project(simple)))
    cache = {}
    choices = combinations(labels, length)
    if extra_labels:
        choices = (subset + (other,) for subset in combinations(labels, length)
                   for other in extra_labels)
    for chosen in choices:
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
