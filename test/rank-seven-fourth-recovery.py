"""Compare the closed rank-seven formula with the full source relation lattice."""

import argparse
from collections import Counter
from math import lcm
from pathlib import Path
from random import Random
from runpy import run_path


tools = Path(__file__).resolve().parents[1] / "tools"
fourth = run_path(str(tools / "fourth-boundary.py"))


def check(q, limit):
    factors, classes, source_order = fourth["recovery_data"](q, 7)
    if Counter(factors) != dict(fourth["closed_factors"](q, 7)):
        raise ArithmeticError(("closed invariant factors differ", q))
    degrees = fourth["third"]["arithmetic"]["orbit_degrees"](q, 7)
    starts = {d: degrees.index(d) for d in set(degrees)}
    labels = [tuple((degrees[i], i-starts[degrees[i]], k) for i,k in t) for t in classes]
    rng = Random(70010 + q)
    cases = list(range(len(classes)))
    if limit is not None and limit < len(cases):
        cases = rng.sample(cases, limit)

    def compare(combination):
        terms = [(n, labels[i]) for n, i in combination]
        p_part, coprime_part = fourth["rank_seven_orders"](q, terms)
        expected = source_order(combination)
        if expected != (0, p_part * coprime_part):
            raise ArithmeticError((q, terms, p_part, coprime_part, expected))

    for i in cases:
        compare([(1, i)])
    mixed = []
    for _ in range(60):
        i = rng.randrange(len(classes))
        j = rng.randrange(len(classes))
        mixed.append([(rng.choice((-q, -1, 1, q)), i), (rng.choice((-q, -1, 1, q)), j)])
    jordan = labels.index(((1, 0, 7),))
    septic = labels.index(((7, 0, 1),))
    split_block = labels.index(((1, 0, 1), (1, 0, 6)))
    M, B = q*q - 1, q**4 - 1
    mixed.extend(([], [(1, jordan), (-1, jordan)], [(M*B, jordan), (q**3, septic)],
                  [(q**3*M*B, jordan)]))
    for combination in mixed:
        compare(combination)
    if (source_order([(M*B, jordan), (q**3, septic)])[1] != lcm(*factors)
            or source_order([(1, split_block)])[1] != lcm(*factors)
            or source_order([(1, jordan)])[1] != q**3*(q+1)*B
            or source_order([(1, septic)])[1] != M*B):
        raise ArithmeticError(("class witnesses", q))
    print(f"q={q}: invariant factors, {len(cases)} single values and {len(mixed)} "
          "signed combinations agree with the independent source Smith calculation.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fields", nargs="*", type=int, default=[2, 3])
    parser.add_argument("--limit", type=int, help="sample at most this many single classes per field")
    args = parser.parse_args()
    for q in args.fields:
        check(q, args.limit)
