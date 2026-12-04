"""Reconstruct S_6/L_{6,8} for q=2 from the actual boundary and stable Weil columns."""

import argparse
from collections import Counter
from math import gcd
from pathlib import Path
from random import Random
from runpy import run_path


third = run_path(str(Path(__file__).with_name("rank-five-third.py")))
arith = third["arith"]
require = arith["require"]


def check(terms=(), show_classes=False):
    q, rank = 2, 6
    degrees = arith["orbit_degrees"](q, 12)
    levels = arith["class_types"](degrees, 12)
    sources = levels[rank]
    column = arith["column_function"](q, degrees, sources)
    stable, stable_reps = third["stable_basis"](levels, degrees, rank, column)
    print(
        f"{len(sources)} source classes, {len(levels[8])} boundary targets, "
        f"{len(levels[12])} stable targets ({stable_reps} orbit representatives)",
        flush=True,
    )

    def coordinates(v):
        row = arith["coordinates"](v, stable)
        require(row is not None, "outside the verified stable lattice")
        return row

    rows, pivots = third["echelon"]((coordinates(column(t)) for t in levels[8]), len(sources))
    factors, image, contains = third["quotient"](rows, pivots, len(sources))
    expected = {2: 1, 6: 2, 12: 16, 24: 2, 360: 1, 720: 2, 0: 1}
    require(Counter(factors) == expected, f"unexpected Smith factors {factors}")
    print("Smith factor multiplicities (0 denotes a free direction):", dict(Counter(factors)))
    sizes = [arith["centralizer"](q, degrees, t) for t in sources]

    def verify(combination):
        values = [0] * len(sources)
        for coefficient, i in combination:
            require(0 <= i < len(sources), "source class index out of range")
            values[i] += coefficient * sizes[i]
        coordinates_in_stable = coordinates(values)
        v = image(coordinates_in_stable)
        order = third["order_of_image"](v, factors)
        if order is not None:
            require(contains([order * x for x in coordinates_in_stable]), "reported multiplier fails")
            for p in arith["prime_divisors"](order):
                require(
                    not contains([(order // p) * x for x in coordinates_in_stable]),
                    "reported multiplier is not minimal",
                )
        return v, order

    hist = Counter()
    single = []
    for i, t in enumerate(sources):
        v, order = verify([(1, i)])
        single.append(v)
        hist[order] += 1
        if show_classes:
            print(f"class {i}, inverse orbit/block labels {t}, image {v}, multiplier {order}")
    require(hist == {None: 243, 180: 30, 360: 6, 720: 45}, "individual order histogram")
    print("Individual least multipliers (None denotes infinite order):", dict(hist), flush=True)

    rng = Random(608)
    free = factors.index(0)
    for sample in range(32):
        a, b = rng.randrange(len(sources)), rng.randrange(len(sources))
        if sample % 2:
            # Cancel the free component exactly, including pairs of infinite-order values.
            ca, cb = single[b][free], -single[a][free]
            divisor = gcd(ca, cb) or 1
            ca, cb = ca // divisor, cb // divisor
        else:
            ca, cb = rng.randint(-7, 7), rng.randint(-7, 7)
        combination = [(ca, a), (cb, b)]
        value, _ = verify(combination)
        raw = [ca * x + cb * y for x, y in zip(single[a], single[b])]
        require(value == tuple(z % d if d else z for z, d in zip(raw, factors)), "signed images")
    print("32 signed combinations verified by exact stable-lattice coordinates.")
    if terms:
        v, order = verify(terms)
        print(f"Combined Smith image {v}; least positive multiplier {order}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--classes", action="store_true", help="print inverse-labelled class images")
    parser.add_argument(
        "--term", nargs=2, type=int, action="append", default=[], metavar=("COEFFICIENT", "CLASS_ID")
    )
    args = parser.parse_args()
    check(args.term, args.classes)
