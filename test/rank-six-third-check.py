"""Check third-boundary recovery in ranks six and eight using actual boundary columns."""

import argparse
from collections import Counter, defaultdict
from math import gcd, lcm
from pathlib import Path
from random import Random
from runpy import run_path


root = Path(__file__).resolve().parent.parent
projected = run_path(str(root / "test" / "rank-five-third-projections.py"))
arith = projected["arith"]
require = projected["require"]


def check(q, rank=6):
    boundary = 2*rank-3
    degrees = arith["orbit_degrees"](q, boundary)
    levels = arith["class_types"](degrees, boundary)
    sources = levels[rank]
    column = arith["column_function"](q, degrees, sources)
    generators, sizes, simple = projected["generator_classes"](q, degrees, levels, column, rank)
    width = len(generators)+1
    kernel = [[int(i == j) for i in range(width)] for j in range(width)]

    # The joint product uses every permutation of the distinguished labels,
    # so its single-class orders are constant on unmarked orbit profiles.
    shapes = defaultdict(list)
    for i, t in enumerate(sources):
        shapes[projected["profile"](t, degrees, {})].append(i)
    representatives = [ids[0] for ids in shapes.values()]
    rng = Random(q)
    combinations = []
    for sample in range(32):
        terms = [(rng.randrange(-12, 13), rng.randrange(len(sources))) for _ in range(4)]
        final = -sum(c for c, _ in terms) if sample % 2 else rng.randrange(-12, 13)
        combinations.append(terms + [(final, rng.randrange(len(sources)))])
    class_id = {t: i for i, t in enumerate(sources)}
    # Each step adds respectively a scalar mark, a Jordan-plane mark,
    # and no mark. All four individual values have the full order.
    chain = [((degrees.index(rank), 1),), ((0, 1), (degrees.index(rank-1), 1)),
             ((0, 2), (degrees.index(rank-2), 1)), ((0, rank),)]
    for left, right in zip(chain, chain[1:]):
        combinations.append([(1, class_id[right]), (-1, class_id[left])])
    probes = sorted(set(representatives) | {i for terms in combinations for _, i in terms})
    position = {class_id: j for j, class_id in enumerate(probes)}
    probe_types = [sources[i] for i in probes]
    probe_sizes = [arith["centralizer"](q, degrees, t) for t in probe_types]
    probe_order, combination_order = [1]*len(probes), [1]*len(combinations)
    print(f"U_{rank}({q}): {len(sources)} source classes, {len(levels[boundary])} targets at rank {boundary}",
          flush=True)
    for degree, length, extra_degree in ((2, 1, 0), (1, 2, 0), (1, 1, 2)):
        labels = [i for i, d in enumerate(degrees) if d == degree]
        extras = [i for i, d in enumerate(degrees) if d == extra_degree]
        if not labels or (extra_degree and not extras):
            continue
        maps = projected["projected_maps"](q, degrees, levels, column,
                                            generators + probe_types, sizes + probe_sizes,
                                            simple, labels, length, rank, q*q*(q**4-1), extras)
        for modulus, row in maps:
            selected = row[:len(generators)] + (row[-1],)
            kernel = projected["impose_congruence"](kernel, modulus, selected)
            values = row[len(generators):-1]
            for j, v in enumerate(values):
                probe_order[j] = lcm(probe_order[j], modulus//gcd(modulus, v))
            for j, terms in enumerate(combinations):
                value = sum(c*values[position[i]] for c, i in terms)
                combination_order[j] = lcm(combination_order[j], modulus//gcd(modulus, value))

    rows, pivots = projected["third"]["echelon"](kernel, width)
    lower, _, _ = projected["third"]["quotient"](rows, pivots, width)
    m, M = q+1, q*q-1
    expected = [q*M]*m + [q*q*M]*(m*m-m-1) + [q*q*(q**4-1)]
    require(list(lower) == expected, f"unexpected target-side lower bound {lower}")
    print(f"  stabilizer projections jointly contain invariant factors {dict(Counter(lower))}",
          flush=True)

    # The source-presentation computation uses exact Hall relations and no
    # boundary targets. Equal orders imply injectivity into the joint image.
    source = run_path(str(root / "tools" / "third-boundary.py"))
    closed = run_path(str(root / "tools" / "rank-six-third-recovery.py"))
    factors, source_types, order = source["recovery_data"](q, rank)
    require(source_types == sources and factors == list(lower), "source-vs-target factor mismatch")
    starts = {d: degrees.index(d) for d in set(degrees)}

    def closed_order(terms):
        blocks = [(c, [(degrees[i], i-starts[degrees[i]], k) for i, k in sources[t]])
                  for c, t in terms]
        return closed["recovery"](q, blocks, rank)[0]

    histogram = Counter()
    for ids in shapes.values():
        observed = probe_order[position[ids[0]]]
        require(observed == order([(1, ids[0])]), "source-vs-target single-class order mismatch")
        require(all(closed_order([(1, i)]) == observed for i in ids), "closed single-class test")
        histogram[observed] += len(ids)
    require(histogram == {q*q*(q**4-1): len(sources)}, "individual class multiplier mismatch")
    for terms, observed in zip(combinations, combination_order):
        require(observed == order(terms) == closed_order(terms), "three-way signed order mismatch")
    require(combination_order[-3:] == [q*M, q*q*M, 1], "scalar/Jordan/equal-mark differences")
    print(f"  {len(sources)} individual multipliers in {len(shapes)} relabelling profiles: "
          f"{dict(histogram)}; {len(combinations)} signed combinations agree;"
          f" three example differences {combination_order[-3:]}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("q", type=int, nargs="?", choices=(2, 3, 4))
    parser.add_argument("--rank", type=int, choices=(6, 8), default=6)
    args = parser.parse_args()
    q = args.q or (2 if args.rank == 8 else 3)
    if args.rank == 8 and q != 2:
        parser.error("the rank-eight target-column check covers q=2")
    check(q, args.rank)
