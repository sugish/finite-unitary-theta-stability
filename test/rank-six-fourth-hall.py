"""Compute the fourth boundary by eliminating the target Hall rows before the source relations."""

import argparse
from collections import Counter
from math import gcd, lcm, prod
from pathlib import Path
from random import Random
from runpy import run_path


root = Path(__file__).resolve().parent.parent
source = run_path(str(root / "tools" / "third-boundary.py"))
smith = run_path(str(root / "test" / "rank-five-third.py"))
arith = source["arithmetic"]


def add(row, other, coefficient):
    for key, value in other.items():
        z = row.get(key, 0) + coefficient * value
        if z:
            row[key] = z
        elif key in row:
            del row[key]


def unit_pivots(rows, width, inverted=()):
    # Each substitution uses only free coordinates at the time it is made.
    # Path compression always preserves the exact class in the current quotient.
    substitutions, relations = {}, []

    def expand(key):
        if key not in substitutions:
            return {key: 1}
        original = substitutions[key]
        if any(i in substitutions for i in original):
            result = {}
            for i, z in original.items():
                add(result, expand(i), z)
            substitutions[key] = result
        return substitutions[key]

    while True:
        initial = len(substitutions)
        remaining = []
        for row in rows:
            reduced = {}
            for i, z in row.items():
                add(reduced, expand(i), z)
            if not reduced:
                continue
            if inverted:
                common = gcd(*reduced.values())
                divisor = 1
                for p in inverted:
                    while common % p == 0:
                        common //= p
                        divisor *= p
                if divisor != 1:
                    reduced = {i: z // divisor for i, z in reduced.items()}
            candidates = [i for i, z in reduced.items() if abs(z) == 1]
            if not candidates:
                remaining.append(reduced)
                continue
            pivot = max(candidates)
            sign = -reduced.pop(pivot)
            substitutions[pivot] = {i: sign * z for i, z in reduced.items()}
        if initial == len(substitutions):
            relations = remaining
            break
        rows = remaining
    free = [i for i in range(width) if i not in substitutions]
    positions = {k: j for j, k in enumerate(free)}

    def dense(row):
        v = [0] * len(free)
        for i, z in row.items():
            v[positions[i]] = z
        return tuple(v)

    basis = [dense(expand(i)) for i in range(width)]
    return basis, set(dense(r) for r in relations)


def primary_diagonal(rows, width, p, power, probes):
    """Smith factors and probe images over Z/p^power, using packed integer lanes."""
    period = p**power
    b = period.bit_length()
    # Entries of a row plus a scaled pivot are less than period^2. For such
    # an entry x, floor(x*ceil(2^scale/d)/2^scale) equals floor(x/d) for
    # every d<=period: the error is less than 1/d. The wider lanes keep the
    # products disjoint so ordinary integer operations perform this reduction
    # in parallel on all the coordinates. A power of two needs only masking.
    scale = 3 * b + 1
    spacing = 8 * ((scale + 2 * b + 9) // 8)
    unit = sum(1 << (spacing * i) for i in range(width))
    mask = unit * ((1 << b) - 1)

    def pack(v):
        return int.from_bytes(b"".join((x % period).to_bytes(spacing // 8, "little") for x in v), "little")

    data = {s for row in rows if (s := pack(row))}
    columns = list(range(width))
    factors, changes = [], []
    for j in range(power):
        modulus = p ** (power - j)
        reciprocal = ((1 << scale) + modulus - 1) // modulus

        def reduce(v):
            if p == 2:
                return v & ((modulus - 1) * unit)
            return v - modulus * (((v * reciprocal) >> scale) & mask)

        remaining = []
        for i in columns:
            shift = spacing * i
            low = (1 << b) - 1
            best = next((s for s in data if ((s >> shift) & low) % p), None)
            if best is None:
                remaining.append(i)
                continue
            data.remove(best)
            pivot = reduce(best * pow((best >> shift) & low, -1, modulus))
            new = set()
            for s in data:
                a = (s >> shift) & low
                if a:
                    s = reduce(s + (modulus - a) * pivot)
                if s:
                    new.add(s)
            data = new
            factors.append(p**j)
            # This unit in the divided matrix is a p^j relation at full
            # precision. Its other entries prescribe the column operations.
            changes.append((shift, pivot, p**j))
        columns = remaining
        if not data:
            break
        # Every remaining entry is divisible by p: proceed to the next layer.
        reciprocal_p = ((1 << scale) + p - 1) // p
        data = {((s * reciprocal_p) >> scale) & mask for s in data}
    reciprocal = ((1 << scale) + period - 1) // period
    values = []
    for probe in probes:
        v, image = pack(probe), []
        for shift, pivot, pivot_order in changes:
            coefficient = (v >> shift) & ((1 << b) - 1)
            if pivot_order > 1:
                image.append(coefficient % pivot_order)
            if coefficient:
                v += (period - coefficient) * pivot
                v = (
                    (v & ((period - 1) * unit))
                    if p == 2
                    else v - period * (((v * reciprocal) >> scale) & mask)
                )
        image.extend((v >> (spacing * i)) & ((1 << b) - 1) for i in columns)
        values.append(image)
    return factors + [period] * len(columns), values


def minor_rows(rows, width, modulus):
    """Choose a square minor invertible modulo a prime, preferring short rows."""
    pivots, selected = {}, []
    for row in sorted(rows, key=lambda v: (max(map(abs, v)), sum(bool(x) for x in v))):
        v = [x % modulus for x in row]
        for i in range(width):
            if not v[i]:
                continue
            if i not in pivots:
                inv = pow(v[i], -1, modulus)
                pivots[i] = [(y * inv) % modulus for y in v[i:]]
                selected.append(row)
                break
            a = v[i]
            v[i:] = [(y - a * z) % modulus for y, z in zip(v[i:], pivots[i])]
        if len(selected) == width:
            return selected
    raise ArithmeticError("failed to find a full-rank minor")


def determinant(rows):
    """Fraction-free elimination with row pivoting."""
    mat = [list(row) for row in rows]
    last = 1
    for i in range(len(mat) - 1):
        pivot = next(j for j in range(i, len(mat)) if mat[j][i])
        mat[i], mat[pivot] = mat[pivot], mat[i]
        a = mat[i][i]
        for row in mat[i + 1 :]:
            b = row[i]
            row[i + 1 :] = [(a * x - b * y) // last for x, y in zip(row[i + 1 :], mat[i][i + 1 :])]
        last = a
    return abs(mat[-1][-1])


def away_order(remaining, width, inverted):
    if not width:
        return
    minor = minor_rows(remaining, width, 1000003)
    bound = determinant(minor)
    if not bound:
        raise ArithmeticError("rank defect after removing the free generator")
    for p in inverted:
        while bound % p == 0:
            bound //= p
    print("Prime-to-group-order determinant bound:", bound.bit_length(), "bits", flush=True)
    if bound == 1:
        return
    # The residual index divides bound. Over Z/bound each row operation here
    # is invertible, so unit pivots in every column certify index one.
    pivots = {}
    for row in sorted(remaining, key=lambda v: max(map(abs, v))):
        v = [x % bound for x in row]
        for i in range(width):
            if not v[i]:
                continue
            if i in pivots:
                a = v[i]
                v[i:] = [(y - a * z) % bound for y, z in zip(v[i:], pivots[i])]
            elif gcd(v[i], bound) == 1:
                inv = pow(v[i], -1, bound)
                pivots[i] = [(z * inv) % bound for z in v[i:]]
                break
            else:
                # Dropping this row preserves a valid sublattice certificate.
                break
        if len(pivots) == width:
            return
    raise ArithmeticError(("unresolved determinant primes", bound, len(pivots)))


def check(q, terms=(), show_classes=False):
    r, n = 6, 8
    degrees = arith["orbit_degrees"](q, n)
    levels = arith["class_types"](degrees, n)
    signed_counts = source["subgroup_counts"]
    types = [t for layer in levels[: r + 1] for t in layer]
    pos = {t: i for i, t in enumerate(types)}

    def boundary_rows():
        # Kill a complement to torsion: the actual simple cubic target
        # has primitive free coordinate -1.
        yield {pos[()]: 1, pos[((degrees.index(3), 1),)]: 1}
        for t in levels[n]:
            yield {pos[s]: z for s, z in signed_counts(t, degrees, q).items() if s in pos}

    basis, relations = unit_pivots(boundary_rows(), len(types))
    width = len(basis[0])
    sources = levels[r]
    lower = len(types) - len(sources)
    print(
        f"U_6({q}): {len(sources)} source types, {len(levels[n])} targets, "
        f"{width} Hall coordinates after unit eliminations",
        flush=True,
    )

    # The top injections in even rank are the positive normalized indicators.
    # Eliminating them over Q leaves one congruence modulo the centralizer at
    # each source type. The period times every individual lower generator and
    # the local kernels below generate all integral lifts by the Chinese remainder theorem.
    order = q**15 * prod(q**j - (-1) ** j for j in range(1, 7))
    automorphisms = [
        (-1) ** j * arith["centralizer"](q, degrees, t) for j, layer in enumerate(levels[:r]) for t in layer
    ]
    constraints = []
    free_values = []
    small = {s: signed_counts(s, degrees, q) for layer in levels[1:4] for s in layer}
    line_counts = {s: sum(row.get(a, 0) for a in levels[1]) for s, row in small.items()}
    lifts = [[order * z for z in row] for row in basis[:lower]]
    for j, t in enumerate(sources):
        c = arith["centralizer"](q, degrees, t)
        counts = signed_counts(t, degrees, q)
        f = -sum(counts.get(a, 0) for a in levels[1])
        f += sum(line_counts[s] * counts.get(s, 0) for s in levels[2])
        f += sum((1 - line_counts[s]) * counts.get(s, 0) for s in levels[3])
        free_values.append(f)
        coeff = {pos[s]: b * automorphisms[pos[s]] for s, b in counts.items() if s != t}
        constraints.append((c, coeff))
        top = [(i, v) for i, v in enumerate(basis[lower + j]) if v]
        for i, a in coeff.items():
            factor = (order // c) * a
            for k, v in top:
                lifts[i][k] -= factor * v

    relations.update(tuple(v) for v in lifts if any(v))
    primes = set(arith["prime_divisors"](q))
    for j in range(1, 7):
        primes.update(arith["prime_divisors"](q**j - (-1) ** j))
    for p in sorted(primes):
        period = source["primary_part"](order, p)
        kernel = source["constraint_kernel"](constraints, lower, p, period)
        for g in kernel:
            v = [0] * width
            for i, z in g.items():
                v = [x + z * y for x, y in zip(v, lifts[i])]
            if any(x % period for x in v):
                raise ArithmeticError("nonintegral lift")
            if any(v):
                relations.add(tuple(x // period for x in v))
    print(f"{len(relations)} distinct integral relations", flush=True)
    sizes = [c for c, _ in constraints]
    free_row = [v * (order // c) for v, c in zip(free_values, sizes)]
    column = arith["column_function"](q, degrees, sources)

    def mean_numerator(t):
        return sum(a * b for a, b in zip(column(t), free_row))

    # Every equal-degree relabelling fixes the displayed formula for free_values.
    if any(
        mean_numerator(t) % order
        for layer in levels[: r + 1]
        for t in smith["representatives"](layer, degrees, set(), r)
    ):
        raise ArithmeticError("the proposed free coordinate must be integral on the stable lattice")
    if any(mean_numerator(t) for t in smith["representatives"](levels[n], degrees, set(), r)):
        raise ArithmeticError("the free coordinate must vanish on boundary columns")
    cubic = ((degrees.index(3), 1),)
    if mean_numerator(cubic) != -order:
        raise ArithmeticError("the cubic column must be a primitive free complement")
    # First simplify away from the primes dividing the group order. Dividing
    # a relation by one of those primes preserves this localized module.
    candidates = sorted(
        (r for r in relations if any(r)), key=lambda v: (sum(x != 0 for x in v), max(map(abs, v)))
    )
    sparse = ({i: z for i, z in enumerate(row) if z} for row in candidates)
    reduced, others = unit_pivots(sparse, width, inverted=primes)
    print("Away from group order, remaining width", len(reduced[0]), "and rows", len(others), flush=True)
    away_order(others, len(reduced[0]), primes)
    # A precision guess is enough: one extra p-adic digit, with no pivot at
    # the cap, certifies that none of the reported factors was truncated.
    proposed_exponent = {2: 720, 3: 51840}[q]
    factors = [1] * width
    finite_moduli = []
    finite_images = [[] for t in sources]
    for p in sorted(primes):
        period = source["primary_part"](proposed_exponent, p)
        power = 0
        while p**power < period:
            power += 1
        primary, images = primary_diagonal(relations, width, p, power + 1, basis[lower:])
        if p ** (power + 1) in primary:
            raise ArithmeticError("additional p-adic precision needed")
        factors = [a * b for a, b in zip(factors, primary)]
        finite_moduli.extend(d for d in primary if d > 1)
        for dest, local in zip(finite_images, images):
            dest.extend(local)
        print(p, dict(Counter(primary)), flush=True)
    print(
        "Torsion Smith multiplicities:",
        dict(Counter(v for v in factors if v > 1)),
        "; free rank 1",
        flush=True,
    )

    def recover(combination):
        for a, i in combination:
            if not 0 <= i < len(sources):
                raise ValueError("class index out of range")
        free = sum(a * free_values[i] for a, i in combination)
        if free:
            return None
        v = [sum(a * finite_images[i][j] for a, i in combination) for j in range(len(finite_moduli))]
        return lcm(*(d // gcd(d, a) for d, a in zip(finite_moduli, v)))

    histogram = Counter(recover([(1, i)]) for i in range(len(sources)))
    print("Single-class least multipliers (None denotes infinite order):", dict(histogram), flush=True)
    # Test the orbit-order-four congruences on the free kernel. At both
    # fields the order of -q modulo 5 is four. The cubic Jordan class has
    # free value one and no scalar line, so it supplies a correction for
    # every individual class, including those of infinite order.
    reference_cubic = sources.index(((degrees.index(3), 2),))
    if free_values[reference_cubic] != 1:
        raise ArithmeticError("wrong free value on the cubic Jordan class")
    modulus = source["primary_part"](q * q + 1, 5)
    scalars = [line[0][0] for line in levels[1]]
    for i, t in enumerate(sources):
        blocks = Counter(o for o, _ in t)
        residues = [(-q) ** blocks[a] - free_values[i] for a in scalars]
        expected = modulus // gcd(modulus, *residues)
        order_on_kernel = recover([(1, i), (-free_values[i], reference_cubic)])
        if order_on_kernel is None or source["primary_part"](order_on_kernel, 5) != expected:
            raise ArithmeticError(("incorrect order-four residue", i))
    print("The order-four formula agrees on every free-corrected indicator.")
    # Compare only after the target calculation has finished. Its Smith
    # reduction and images did not use the compressed fourth-boundary paper.
    other = run_path(str(root / "tools" / "fourth-boundary.py"))
    reference, classes, direct = other["recovery_data"](q)
    if classes != sources or reference != [z for z in factors if z > 1]:
        raise ArithmeticError("the target and source calculations have different invariant factors")
    starts = {d: degrees.index(d) for d in set(degrees)}
    block_labels = [[(degrees[o], o - starts[degrees[o]], length) for o, length in t] for t in sources]

    def compare(combination):
        free = sum(a * free_values[i] for a, i in combination)
        multiplier = recover(combination)
        if direct(combination) != (free, multiplier):
            raise ArithmeticError(("signed recovery differs", combination))
        blocks = [(a, block_labels[i]) for a, i in combination]
        if sum(a * other["free_coordinate"](q, t) for a, t in blocks) != free:
            raise ArithmeticError(("block-label free coordinate differs", combination))
        if multiplier is not None and other["away_multiplier"](q, blocks) != source["primary_part"](multiplier, 5):
            raise ArithmeticError(("block-label order-four multiplier differs", combination))

    for i in range(len(sources)):
        compare([(1, i)])
    rng = Random(608 + q)
    for j in range(64):
        a, b = rng.randrange(len(sources)), rng.randrange(len(sources))
        if j % 2:
            ca, cb = free_values[b], -free_values[a]
            divisor = gcd(ca, cb) or 1
            ca, cb = ca // divisor, cb // divisor
        else:
            ca, cb = rng.randint(-7, 7), rng.randint(-7, 7)
        compare([(ca, a), (cb, b)])
    print("All single-class values and 64 signed combinations agree with the source formula.")
    # If every scalar occurs, there is no extra residue for an unused label.
    scalar_classes = [sources.index(tuple((a, j) for j in (1, 1, 1, 1, 2))) for a in scalars]
    for indices, expected in ((scalar_classes, 1), (scalar_classes[:-1], 5)):
        combo = [(1, i) for i in indices]
        combo.append((-sum(free_values[i] for i in indices), reference_cubic))
        compare(combo)
        if source["primary_part"](recover(combo), 5) != expected:
            raise ArithmeticError(("all-scalar residue test differs", combo))
    if show_classes:
        for i, t in enumerate(sources):
            print(
                i,
                t,
                "free",
                free_values[i],
                "primary residues",
                finite_images[i],
                "multiplier",
                recover([(1, i)]),
            )
    if terms:
        print("Signed least multiplier:", recover(terms))
    return factors, sources, recover


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("q", type=int, choices=(2, 3))
    parser.add_argument(
        "--term", action="append", type=int, nargs=2, default=[], metavar=("COEFF", "CLASS_ID")
    )
    parser.add_argument("--classes", action="store_true")
    args = parser.parse_args()
    if not source["prime_power"](args.q):
        parser.error("field size must be a prime power")
    check(args.q, args.term, args.classes)
