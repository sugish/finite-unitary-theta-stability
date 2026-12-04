"""Exact third-boundary Smith groups and class images at ranks five through seven."""

import argparse
from collections import Counter
from itertools import chain
from math import gcd, lcm
from pathlib import Path
from runpy import run_path


shared = run_path(str(Path(__file__).with_name("rank-three-second.py")))
arith = shared["arith"]
require = arith["require"]
representatives = shared["shared"]["representatives"]


def echelon(vectors, width):
    """Integer row echelon span with pivot columns retained, also for deficient rank."""
    rows = [list(v) for v in dict.fromkeys(map(tuple, vectors))]
    pivots = []
    for col in range(width):
        h = len(pivots)
        while True:
            active = [i for i in range(h, len(rows)) if rows[i][col]]
            if not active:
                break
            i = min(active, key=lambda j: abs(rows[j][col]))
            rows[h], rows[i] = rows[i], rows[h]
            pivot = rows[h][col]
            again = False
            for i in range(h+1, len(rows)):
                if rows[i][col]:
                    a, remainder = divmod(rows[i][col], pivot)
                    if a:
                        rows[i] = [u-a*v for u, v in zip(rows[i], rows[h])]
                    again |= bool(remainder)
            if not again:
                if pivot < 0:
                    rows[h] = [-v for v in rows[h]]
                pivots.append(col)
                break
    require(not any(map(any, rows[len(pivots):])), "remaining echelon relations")
    rows = rows[:len(pivots)]
    # Reduce the entries above each pivot. Unit-pivot columns then have a
    # single nonzero entry, so they can be removed before the Smith step.
    for i, col in enumerate(pivots):
        for j in range(i):
            a = rows[j][col] // rows[i][col]
            if a:
                rows[j] = [u-a*v for u, v in zip(rows[j], rows[i])]
    return rows, pivots


def quotient(rows, pivots, width):
    sparse = [[(j, v) for j, v in enumerate(row) if v] for row in rows]

    def contains(vector):
        rest = list(vector)
        for i, col in enumerate(pivots):
            a, rem = divmod(rest[col], rows[i][col])
            if rem:
                return False
            if a:
                for j, v in sparse[i]:
                    rest[j] -= a*v
        return not any(rest)

    units = {col: row for row, col in zip(rows, pivots) if row[col] == 1}
    keep = [j for j in range(width) if j not in units]
    reduced = [[row[j] for j in keep] for row, col in zip(rows, pivots) if col not in units]
    if reduced:
        diag, change = shared["smith"](reduced)
    else:
        diag = []
        change = [[int(i == j) for j in range(len(keep))] for i in range(len(keep))]
    moduli = diag + [0]*(len(keep)-len(diag))
    active = [i for i, d in enumerate(moduli) if d != 1]
    factors = tuple(moduli[i] for i in active)

    def image(coords):
        # Use each unit-pivot relation to express its coordinate in the
        # remaining columns, then apply the tracked unimodular Smith change.
        v = [coords[j]-sum(coords[k]*row[j] for k, row in units.items()) for j in keep]
        x = [sum(y*row[i] for y, row in zip(v, change)) for i in active]
        return tuple(y % d if d else y for y, d in zip(x, factors))

    return factors, image, contains


def stable_basis(levels, degrees, r, column):
    integer_basis = arith["integer_row_basis"]
    stable = integer_basis(map(column, chain.from_iterable(levels[:r+1])))
    f = degrees.index(r)
    sample = [t+((degrees.index(2*r-j), 1),) for j in range(r) for t in levels[j]]
    sample.extend(t+((f, 1),) for t in levels[r])
    sample.append(((f, 2),))
    require({tuple(sorted(t)) for t in sample} <= set(levels[2*r]), "invalid endpoint sample")
    arith["relative_matrix"](stable, integer_basis(map(column, sample)))
    # Equal-degree permutations preserve the whole low-weight span.
    reps = representatives(levels[2*r], degrees, set(), r)
    for t in reps:
        require(arith["coordinates"](column(t), stable) is not None, "endpoint upper inclusion")
    return stable, len(reps)


def order_of_image(v, factors):
    if any(z for z, d in zip(v, factors) if not d):
        return None
    return lcm(*(d//gcd(d, z) for z, d in zip(v, factors) if d))


def two_box_marks(q, degrees, target, labels, pairs):
    """Signed counts of submodules of each scalar and each weight-two type."""
    X = -q
    counts = Counter(o for o, _ in target)
    long = Counter(o for o, k in target if k >= 2)
    beta = {a: (X**counts[a]-1)//(X-1) for a in labels}
    marked = []
    for mu in pairs:
        a, length = mu[0]
        if degrees[a] == 2:
            v = (q**(2*counts[a])-1)//(q*q-1)
        elif length == 2:
            # Count generators of a cyclic two-block, then divide by its
            # number of generators. The X-torsion kernel has dimension b.
            b = counts[a]
            v = (X**(b+long[a])-X**b)//(X*(X-1))
        elif mu[1][0] == a:
            b = counts[a]
            v = 0 if b < 2 else (X**b-1)*(X**(b-1)-1)//((X*X-1)*(X-1))
        else:
            v = beta[a]*beta[mu[1][0]]
        marked.append(v)
    return list(beta.values()), marked


def check_marked_images(q, r, degrees, levels, sources, column_image, images, factors):
    labels = [a for a, d in enumerate(degrees) if d == 1]
    pairs = levels[2]
    P = (degrees.index(r-2), 1)
    sign = (-1)**(r+1)
    x = column_image(levels[r-3][0])
    u = column_image((P,))
    y = [[v-p-s for v, p, s in zip(column_image(((a,r-2),)), u, x)] for a in labels]
    z = []
    for mu in pairs:
        beta, _ = two_box_marks(q, degrees, mu, labels, pairs)
        support = sources.index(tuple(sorted(mu+(P,))))
        z.append([sign*v-s-sum(b*t for b,t in zip(beta,ys))
                  for v,s,ys in zip(images[support],x,zip(*y))])
    profiles = set()
    for source, observed in zip(sources, images):
        beta, marked = two_box_marks(q, degrees, source, labels, pairs)
        predicted = [sign*(s+sum(b*v for b,v in zip(beta,ys))+sum(h*v for h,v in zip(marked,zs)))
                     for s,ys,zs in zip(x,zip(*y),zip(*z))]
        require(all((v-w) % d == 0 if d else v == w
                    for v,w,d in zip(predicted,observed,factors)), f"marked formula at {source}")
        profiles.add((tuple(beta),tuple(marked)))
    return len(profiles), len(set(images))


def check(q, r, show_classes, show_columns, terms):
    n = 2*r-3
    degrees = arith["orbit_degrees"](q, 2*r)
    levels = arith["class_types"](degrees, 2*r)
    sources = levels[r]
    column = arith["column_function"](q, degrees, sources)
    stable, endpoint_reps = stable_basis(levels, degrees, r, column)
    if r >= 7:
        print(f"  stable basis verified against {endpoint_reps} endpoint representatives",
              flush=True)

    def coords(v):
        row = arith["coordinates"](v, stable)
        require(row is not None, "outside the verified stable lattice")
        return row

    if (q, r) == (2, 5):
        sample = levels[n]
        tests = ()  # The whole target layer is already in the sample.
    else:
        fixed = set()
        sample = [t+((degrees.index(n-j), 1),) for j in range(r-3) for t in levels[j]]
        for degree in range(r, r-4, -1):
            label = degrees.index(degree)
            fixed.add(label)
            for size in range(1, n//degree+1):
                sample.extend(t+((label, size),) for t in levels[n-degree*size])
        require({tuple(sorted(t)) for t in sample} <= set(levels[n]), "invalid boundary sample")
        # Every family uses a full target level with fixed padding. The long
        # padding labels are invisible, and the four shorter ones are fixed.
        tests = representatives(levels[n], degrees, fixed, r)
    rows, pivots = echelon((coords(column(t)) for t in sample), len(sources))
    factors, image, contains = quotient(rows, pivots, len(sources))
    for t in tests:
        require(contains(coords(column(t))), f"missing target {t}")

    def verify(row):
        value = image(row)
        order = order_of_image(value, factors)
        if order is not None:
            require(contains([order*z for z in row]), "order does not annihilate the class")
            for p in arith["prime_divisors"](order):
                require(not contains([(order//p)*z for z in row]), "order not minimal")
        return value, order

    print(f"U_{r}({q}): {len(sources)} source classes, {len(levels[n])}/{len(levels[2*r])} "
          f"targets at ranks {n}/{2*r}, boundary/endpoint representatives "
          f"{len(tests) if tests else len(sample)}/{endpoint_reps}; free rank {factors.count(0)}, "
          f"Smith factors {[d for d in factors if d]}", flush=True)
    if show_columns:
        for j, level in enumerate(levels[:r+1]):
            for t in level:
                v, order = verify(coords(column(t)))
                print(f"  weight {j}, target {t}, image {v}, order {order}")
    histogram = Counter()
    sizes = []
    images = []
    for i, source in enumerate(sources):
        z = [0]*len(sources)
        size = arith["centralizer"](q, degrees, source)
        sizes.append(size)
        z[i] = size
        value, order = verify(coords(z))
        images.append(value)
        histogram[order] += 1
        if r == 5:
            if len(source) == 1 and degrees[source[0][0]] == 5:
                expected = 90 if q == 2 else 1920
            elif q == 2 and any(degrees[o] == 1 and k == 3 for o, k in source):
                expected = 60
            else:
                expected = 180 if q == 2 else 5760
            require(order == expected, f"single-class exception at {source}")
        if show_classes:
            print(f"  class {i}, inverse orbit/block labels {source}, image {value}, "
                  f"least multiplier {order}")
    print(f"  single-class least multiplier counts {dict(histogram)}", flush=True)
    profile_count, image_count = check_marked_images(
        q, r, degrees, levels, sources, lambda t: image(coords(column(t))), images, factors)
    print(f"  signed marked formula verified on all {len(sources)} classes, "
          f"{profile_count} marked profiles, {image_count} distinct Smith images", flush=True)
    if terms:
        z = [0]*len(sources)
        for coefficient, class_id in terms:
            require(0 <= class_id < len(sources), f"no such class {class_id}")
            z[class_id] += coefficient*sizes[class_id]
        value, order = verify(coords(z))
        print(f"  signed combination {terms}, image {value}, least multiplier {order}, "
              f"universally recoverable: {order == 1}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("q", nargs="?", type=int, choices=(2, 3),
                        help="field size (2 or 3 in rank five, 2 in higher ranks)")
    parser.add_argument("--rank", type=int, choices=(5, 6, 7), default=5)
    parser.add_argument("--classes", action="store_true", help="list every inverse-class indicator")
    parser.add_argument("--columns", action="store_true", help="list all low-weight column images")
    parser.add_argument("--term", action="append", nargs=2, type=int, metavar=("COEFF", "CLASS_ID"),
                        help="add a signed multiple of a class evaluation; IDs are in --classes")
    args = parser.parse_args()
    fields = [args.q] if args.q else ([2, 3] if args.rank == 5 else [2])
    if args.rank > 5 and fields != [2]:
        parser.error("the higher-rank verification supports q=2")
    if args.term and len(fields) != 1:
        parser.error("choose one field size when requesting a signed combination")
    for field in fields:
        check(field, args.rank, args.classes, args.columns, args.term)
