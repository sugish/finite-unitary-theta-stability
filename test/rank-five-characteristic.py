"""Check the defining-characteristic scalar detector on actual Weil columns."""

from fractions import Fraction
from math import gcd, lcm
from pathlib import Path
from runpy import run_path


shared = run_path(str(Path(__file__).with_name("rank-five-q3.py")))
arith = shared["arithmetic"]
require = arith["require"]


def scalar_detector(q, r, degrees, sources, a, b):
    weights = {}
    for source in sources:
        if any(o == b for o, _ in source):
            continue
        local = tuple(part for part in source if part[0] == a)
        if not local:
            continue  # D(empty) = 0
        rest = tuple(part for part in source if part[0] != a)
        values = [(-q)**sum(min(k, j) for _, k in local) for j in (1, 2, 3)]
        difference = 1-values[0]-values[1]+values[2]
        denominator = arith["centralizer"](q, degrees, local)*arith["centralizer"](q, degrees, rest)
        require(denominator == arith["centralizer"](q, degrees, source), "centralizer product")
        value = Fraction((-1)**(r-1)*difference, denominator)
        swapped = tuple(sorted(rest + tuple((b, k) for _, k in local)))
        weights[source] = value
        weights[swapped] = -value
    return weights


def reduce_at_q(value, q):
    require(gcd(value.denominator, q) == 1, f"nonlocal denominator at q={q}: {value}")
    return value.numerator * pow(value.denominator, -1, q) % q


def check(q, r):
    n = 2*r-2
    degrees = arith["orbit_degrees"](q, n)
    levels = arith["class_types"](degrees, n)
    sources = levels[r]
    labels = [i for i, d in enumerate(degrees) if d == 1]
    a, b = labels[:2]
    weights = scalar_detector(q, r, degrees, sources, a, b)
    common = lcm(*(x.denominator for x in weights.values()))
    numerators = [x.numerator*(common//x.denominator) for x in weights.values()]
    column = arith["column_function"](q, degrees, list(weights))

    def evaluate(target):
        # Cancel all factors in the full rational sum before reducing modulo
        # q. Its individual weights can have defining-characteristic poles.
        numerator = sum(w*v for w, v in zip(numerators, column(target)))
        return reduce_at_q(Fraction(numerator, common), q)

    # Inverse source labels are used throughout. For the normalized class
    # indicator the value is the weight at the row times its centralizer.
    for source in sources:
        indicator = weights.get(source, Fraction(0))*arith["centralizer"](q, degrees, source)
        expected = (-1)**(r-1)*(int(any(o == a for o, _ in source)) -
                                 int(any(o == b for o, _ in source)))
        require(reduce_at_q(indicator, q) == expected % q, f"indicator {source}")
    for label in labels:
        value = evaluate(((label, r-1),))
        require(value == (int(label == a)-int(label == b)) % q, f"scalar block {label}")

    # Every permutation of equal-degree labels fixing a,b preserves the
    # weights. Long orbits and excess block length are invisible to the source.
    # Thus these representative checks cover every column of the listed ranks.
    stable_count = 0
    for rank in (*range(r+1), n):
        reps = shared["representatives"](levels[rank], degrees, {a, b}, r)
        for t in reps:
            value = evaluate(t)
            if rank in (r-2, n):
                require(value == 0, f"nonzero value {value} at rank {rank} on {t}")
        if rank <= r:
            stable_count += len(reps)
    print(f"q={q} r={r}: {stable_count} stable representatives, "
          f"{len(reps)} boundary representatives for {len(levels[n])} targets; "
          f"all {len(sources)} normalized indicators and {len(labels)} scalar blocks checked",
          flush=True)


if __name__ == "__main__":
    for field, rank in ((2, 5), (3, 5), (4, 5), (2, 6), (3, 6), (2, 7)):
        check(field, rank)
