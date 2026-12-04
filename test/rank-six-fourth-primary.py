"""Primary Smith factors of the rank-six fourth boundary, via the injection Gram matrix.

After removing the primitive free generator, write P_s for the marked row
of a lower injection. Eliminating the diagonal top injections formally
gives P_s minus the group mean of I_s times the vector of top marked
values. The latter mean is the small-mark Gram formula computed below.
Its p-denominators divide the largest p-part of a mark centralizer.

Integral relations are precisely those sums of these formal rows whose
top coefficients are integral. The single-source centralizer congruences
test exactly that condition. If H is the p-part of the full group order,
H times every lower row is allowed and the kernel modulo H supplies all
remaining generators. Division by the mark denominator therefore keeps
the full p-local image. A Smith pivot reaching input precision is rejected.
"""

import argparse
from collections import Counter
from functools import cache
from math import gcd, lcm, prod
from pathlib import Path
from runpy import run_path


root = Path(__file__).resolve().parents[1]
fourth = run_path(str(root / "tools" / "fourth-boundary.py"))
source = fourth["third"]
arithmetic = source["arithmetic"]


def check(q, prime, power, terms=()):
    if not source["prime_power"](q) or list(arithmetic["prime_divisors"](prime)) != [prime] or power < 1:
        raise ValueError("expected a prime power q, a prime, and positive precision")
    degrees = arithmetic["orbit_degrees"](q, 6)
    levels = arithmetic["class_types"](degrees, 6)
    lower = [(j, t) for j, layer in enumerate(levels[:6]) for t in layer]
    index = {t: i for i, (_, t) in enumerate(lower)}
    marks = [(j, t) for j in (1, 2, 3) for t in levels[j]]
    width = 1 + len(marks) + len(levels[1])
    columns = {(): 0}
    offset = 1
    for j, t in marks:
        columns[t] = offset
        offset += 2 if j == 1 else 1

    def shape(t):
        return tuple(sorted((degrees[i], tuple(k for a, k in t if a == i)) for i in {a for a, _ in t}))

    @cache
    def shape_centralizer(s):
        ds = [d for d, _ in s]
        return arithmetic["centralizer"](q, ds, tuple((i, k) for i, (_, lengths) in enumerate(s) for k in lengths))

    def centralizer(t):
        return shape_centralizer(shape(t))

    primary = source["primary_part"]
    group = q**15 * prod(q**j - (-1)**j for j in range(1, 7))
    period = primary(group, prime)
    denominator = max(primary(centralizer(t), prime) for t in columns)
    precision = prime**power
    modulus = denominator * precision
    # A weighted sum has at most len(lower) terms with entries and
    # coefficients < modulus. Keep disjoint lanes before reducing it.
    lane = (2 * modulus.bit_length() + (len(lower) + 3).bit_length() + 7) // 8
    shifts = [8 * lane * i for i in range(width)]
    slots = [1 << s for s in shifts]

    def residues(row, divisor=1, limit=modulus):
        # Process consecutive lanes from bytes, avoiding one large integer
        # shift for each entry of a wide row. Check exact p-adic division.
        raw = row.to_bytes(lane * width, "little")
        v = [int.from_bytes(raw[i:i + lane], "little") for i in range(0, len(raw), lane)]
        if divisor != 1 and any(x % divisor for x in v):
            raise ArithmeticError("nonintegral local source relation")
        return [x // divisor % limit for x in v]

    def pack(v):
        return int.from_bytes(b"".join(x.to_bytes(lane, "little") for x in v), "little")

    # The top coordinates are minus the empty, scalar, plane and triple
    # counts. For a lower signed injection I_s, the correction obtained by
    # eliminating top rows is given by its Gram pairing with each mark:
    # (-1)^|s| sum_r B_sr c_r B_tr/c_t, |s|+|t|-|r| <= 6.
    gram = [{} for _ in range(6)]
    weights = {t: j for j, t in lower}
    for t, col in columns.items():
        c = centralizer(t)
        cp = primary(c, prime)
        unit_inverse = pow(c // cp, -1, modulus)
        scaled = denominator // cp * unit_inverse
        for r, count in source["subgroup_counts"](t, degrees, q).items():
            term = (scaled * centralizer(r) * count % modulus) * slots[col]
            for j in range(min(6, 7 - weights[t] + weights[r])):
                gram[j][r] = gram[j].get(r, 0) + term

    signed_aut = [(-1)**j * centralizer(t) for j, t in lower]
    lifted = []
    # Orbits of degree greater than three are invisible to all marks.
    # Often thousands of lower source types give the same packed row.
    distinct_lifts = {}
    for j, t in lower:
        counts = source["subgroup_counts"](t, degrees, q)
        # The u coordinate of the primitive free complement is dropped.
        short = {}
        if j == 2:
            short[0] = 1
        for mu, count in counts.items():
            if not mu or mu not in columns:
                continue
            d = weights[mu]
            if j == 2 + d:
                short[columns[mu]] = count
            if d == 1 and j in (4, 5):
                short[columns[mu] + 1] = (1 if j == 4 else -1) * count
        val = sum((denominator * a % modulus) * slots[col] for col, a in short.items())
        sign = (-1)**j
        val += sum((sign * a % modulus) * gram[j][r] for r, a in counts.items() if r in gram[j])
        packed = pack(residues(val))
        lifted.append(distinct_lifts.setdefault(packed, packed))
    del distinct_lifts

    def constraints():
        for t in levels[6]:
            cp = primary(centralizer(t), prime)
            if cp == 1:
                continue
            counts = source["subgroup_counts"](t, degrees, q)
            row = {index[s]: b * signed_aut[index[s]] for s, b in counts.items() if s != t}
            yield cp, row

    print(f"q={q}, prime={prime}; {len(levels[6])} source classes, {len(lower)} lower types, "
          f"{width} marked coordinates, mark denominator {denominator}", flush=True)
    kernel = source["constraint_kernel"](constraints(), len(lower), prime, period)
    print("Computed the exact local source kernel.", flush=True)

    def relations():
        if period // denominator % precision:
            for row in lifted:
                yield [(period // denominator * z) % precision for z in residues(row)]
        for g in kernel:
            if g:
                row = sum((a % modulus) * lifted[i] for i, a in g.items())
                if row:
                    yield residues(row, denominator, precision)

    calculator = run_path(str(root / "test" / "rank-six-fourth-hall.py"))
    # x has free coordinate zero. It is represented by a weight-two target
    # column, equivalently (up to sign) the indicator of a simple sextic.
    probes = [[1] + [0] * (width - 1)]
    if terms:
        starts = {d: degrees.index(d) for d in set(degrees)}
        combination = [0] * width
        for coefficient, blocks in terms:
            shape = tuple(sorted((starts[d]+i, k) for d, i, k in blocks))
            counts = source["subgroup_counts"](shape, degrees, q)
            for mark, col in columns.items():
                combination[col] -= coefficient * counts.get(mark, 0)
        probes.append(combination)
    factors, images = calculator["primary_diagonal"](relations(), width, prime, power, probes)
    if precision in factors:
        raise ArithmeticError("Smith factor reached the precision bound: increase --power")
    result = dict(Counter(x for x in factors if x > 1))
    print("Primary Smith multiplicities:", result, flush=True)
    def order(image):
        moduli = [v for v in factors if v > 1]
        return lcm(*(d // gcd(d, a) for d, a in zip(moduli, image, strict=True)))

    print("Primary order of the common weight-two column:", order(images[0]), flush=True)
    if terms:
        free = sum(n * fourth["free_coordinate"](q, t) for n, t in terms)
        if free:
            print(f"Free coordinate {free}; no positive multiplier.")
        else:
            local = order(images[1])
            print("Primary part of the least recovery multiplier:", local)
            if q % prime == 0:
                coprime = run_path(str(root / "tools" / "rank-six-fourth-coprime.py"))
                _, away = coprime["recovery"](q, terms)
                print("Prime-to-characteristic part:", away)
                print("Least positive recovery multiplier:", local * away)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("q", type=int, help="prime power; memory grows with the number of rank-six classes")
    parser.add_argument("prime", type=int)
    parser.add_argument("--power", type=int, required=True, help="strict upper bound on the prime-adic exponent")
    parser.add_argument("--term", nargs=2, action="append", default=[], metavar=("COEFFICIENT", "CLASS"),
                        help="inverse-labelled blocks degree.label:length in a character-value combination")
    args = parser.parse_args()
    try:
        inventory = fourth["labels"]["orbit_inventory"](args.q, 6)
        terms = [(int(n), fourth["labels"]["parse_class"](s, inventory)) for n, s in args.term]
        check(args.q, args.prime, args.power, terms)
    except ValueError as exc:
        parser.error(str(exc))
