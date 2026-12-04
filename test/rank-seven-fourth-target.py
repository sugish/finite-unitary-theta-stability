"""At q=2 reconstruct the fourth boundary using every target in rank seven or eight.

The target columns are expanded in the full injection basis. No small-mark
presentation, guessed invariant factor, or proposed recovery test enters the
Smith calculation. The separate source calculation is compared at the end.
"""

import argparse
from collections import Counter
from itertools import chain
from math import gcd, lcm, prod
from pathlib import Path
from random import Random
from runpy import run_path


root = Path(__file__).resolve().parents[1]
hall = run_path(str(root / "test" / "rank-six-fourth-hall.py"))
source = hall["source"]
arith = hall["arith"]


def replay(r=7):
    q, n = 2, 2*r-4
    degrees = arith["orbit_degrees"](q, n)
    levels = arith["class_types"](degrees, n)
    index = {t: j for j, t in enumerate(chain.from_iterable(levels[:r + 1]))}
    subgroups = source["subgroup_counts"]
    # Start with few-block targets. Their sparse unit pivots keep later
    # substitutions small while using every target exactly once.
    targets = sorted(levels[n], key=lambda h: (len(h), sum(degrees[i]*k <= r for i,k in h), h))
    columns = ({index[s]: z for s, z in subgroups(h, degrees, q).items() if s in index}
               for h in targets)
    basis, target_relations = hall["unit_pivots"](columns, len(index))
    width = len(basis[0])
    classes = levels[r]
    lower = len(index) - len(classes)
    print(f"{len(classes)} sources, {len(levels[n])} targets, {width} residual coordinates",
          flush=True)

    group_order = q**(r*(r-1)//2) * prod(q**j - (-1)**j for j in range(1, r + 1))
    signed = [(-1)**j * arith["centralizer"](q, degrees, t)
              for j in range(r) for t in levels[j]]
    lifts = [[group_order * z for z in row] for row in basis[:lower]]
    constraints = []
    for t in classes:
        c = arith["centralizer"](q, degrees, t)
        coeff = {index[s]: signed[index[s]] * z for s, z in subgroups(t, degrees, q).items()
                 if s != t}
        constraints.append((c, coeff))
        top = [(k, value) for k, value in enumerate(basis[index[t]]) if value]
        for j, z in coeff.items():
            # The signed top injection is (-1)^r times the normalized indicator.
            multiple = (-1)**(r+1) * (group_order // c) * z
            for k, value in top:
                lifts[j][k] += multiple * value

    factors = [1] * width
    moduli = []
    coordinates = [[] for t in classes]
    # The rational Gram argument confines torsion to the primes in the group order.
    for p in arith["prime_divisors"](group_order):
        period = source["primary_part"](group_order, p)
        relations = list(target_relations) + source["local_relations"](constraints, lifts, p, period)
        power = 2
        while True:
            primary, images = hall["primary_diagonal"](relations, width, p, power, basis[lower:])
            if p**power not in primary:
                break
            power *= 2
        factors = [a*b for a, b in zip(factors, primary, strict=True)]
        moduli.extend(d for d in primary if d > 1)
        for row, image in zip(coordinates, images, strict=True):
            row.extend(image)

    # All top injections have the same sign, which does not affect orders.
    def multiplier(terms):
        totals = [sum(a * coordinates[i][j] for a, i in terms) for j in range(len(moduli))]
        return lcm(*(d // gcd(d, z) for d, z in zip(moduli, totals, strict=True)))

    other = run_path(str(root / "tools" / "fourth-boundary.py"))
    expected, types, recover = other["recovery_data"](q, r)
    finite = [d for d in factors if d > 1]
    if types != classes or finite != expected:
        raise ArithmeticError("source and target invariant factors disagree")
    histogram = Counter()
    rng = Random(710)
    singles = [[(1, i)] for i in range(len(classes))]
    extra = [[(rng.randint(-5, 5), rng.randrange(len(classes))) for _ in range(4)]
             for _ in range(64)]
    for terms in singles + extra:
        order = multiplier(terms)
        if recover(terms) != (0, order):
            raise ArithmeticError(("recovery disagreement", terms, order))
        if len(terms) == 1:
            histogram[order] += 1
    print("invariant factors:", dict(Counter(finite)))
    print("least single-value multipliers:", dict(sorted(histogram.items())))
    print("All source values and 64 signed combinations agree with the separate source calculation.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rank", type=int, choices=(7, 8), default=7)
    replay(parser.parse_args().rank)
