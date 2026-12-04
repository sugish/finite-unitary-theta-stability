"""Compare the small-mark local tests to an independent integer source-lattice Smith quotient."""

import argparse
from math import gcd, lcm
from pathlib import Path
from random import Random
from runpy import run_path


HERE = Path(__file__).resolve().parent
local = run_path(str(HERE.parent / "tools" / "rank-six-fourth-local-tests.py"))
fourth = local["fourth"]


def compare(q, limit=None):
    _, types, order = fourth["recovery_data"](q, 6)
    degrees = local["third"]["arithmetic"]["orbit_degrees"](q, 6)
    starts = {d: degrees.index(d) for d in set(degrees)}
    labels = [tuple((degrees[i], i-starts[degrees[i]], k) for i,k in shape) for shape in types]
    anchor = labels.index(((3, 0, 2),))
    rng = Random(321 + q)
    selected = list(range(len(types))) if limit is None else rng.sample(range(len(types)), min(limit,len(types)))
    run_count = 0

    def check(terms):
        nonlocal run_count
        f, exact = order(terms)
        free, tuple_order = local["recovery"](q, [(n, labels[i]) for n,i in terms])
        if f != free or (exact is None) != (tuple_order is None):
            raise ArithmeticError(("free coordinate", q, terms, f, free))
        if exact is not None:
            ppart = 1
            while (divisor := gcd(exact, q)) > 1:
                ppart *= divisor
                exact //= divisor
            if lcm(*tuple_order) != ppart:
                raise ArithmeticError(("local order", q, terms, ppart, tuple_order))
        run_count += 1

    for i in selected:
        f, _ = order([(1, i)])
        check([(1, i)])
        check([(1, i), (-f, anchor)])
    for _ in range(100):
        terms = [(rng.randint(-12,12), rng.randrange(len(types))) for i in range(5)]
        free, _ = order(terms)
        check(terms + [(-free, anchor)])
    print(f"q={q}: {len(selected)} individual classes and their free-corrected versions, "
          f"100 signed combinations, {run_count} exact Smith comparisons")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("q", nargs="*", type=int)
    parser.add_argument("--sample", type=int)
    args = parser.parse_args()
    for q in args.q or (2,3):
        compare(q, args.sample)
