"""Compare the closed rank-five and rank-six tests with independent source relations."""

import argparse
from collections import Counter
from pathlib import Path
from random import Random
from runpy import run_path


root = Path(__file__).resolve().parent.parent
closed = run_path(str(root / "tools" / "rank-five-third-recovery.py"))
six = run_path(str(root / "tools" / "rank-six-third-recovery.py"))
source = run_path(str(root / "tools" / "third-boundary.py"))


def check(q, rank=5):
    factors, classes, direct_order = source["recovery_data"](q, rank)
    m, modulus = q+1, q*q-1
    d = q*q*modulus
    if rank == 5:
        expected = [q*modulus] + [d]*(m*m-2) + [d*(q**4-1)]
        calculator = closed
    else:
        expected = [n for n, count in six["invariant_factors"](q) for _ in range(count)]
        calculator = six
    if factors != expected:
        raise ArithmeticError(f"unexpected source invariant factors at q={q}")
    degrees = source["arithmetic"]["orbit_degrees"](q, rank)
    seen, labels = Counter(), []
    for degree in degrees:
        labels.append((degree, seen[degree]))
        seen[degree] += 1
    blocks = [[(*labels[i], length) for i, length in t] for t in classes]
    histogram = Counter()

    def compare(terms):
        actual = calculator["recovery"](q, [(c, blocks[i]) for c, i in terms])[0]
        expected_order = direct_order(terms)
        if actual != expected_order:
            raise ArithmeticError((q, terms, actual, expected_order))
        return actual

    for i in range(len(classes)):
        histogram[compare([(1, i)])] += 1
    rng = Random(q)
    for _ in range(64):
        compare([(rng.randint(-2*d, 2*d), rng.randrange(len(classes))) for _ in range(5)])
    compare([])
    compare([(1, 0), (-1, 0)])
    if rank == 6:
        if histogram != {q*q*(q**4-1): len(classes)}:
            raise ArithmeticError(("rank-six single-class orders", histogram))
        # These consecutive differences isolate a scalar mark, a Jordan
        # two-box mark, and two equal profiles on different source classes.
        inventory = closed["orbit_inventory"](q, 6)
        by_class = {tuple(sorted(t)): i for i, t in enumerate(blocks)}
        witnesses = ["6.0:1", "1.1:1,5.0:1", "1.1:2,4.0:1", "1.1:6"]
        ids = [by_class[tuple(sorted(closed["parse_class"](t, inventory)))] for t in witnesses]
        for left, right, expected_order in zip(ids, ids[1:], [q*modulus, d, 1]):
            if compare([(-1, left), (1, right)]) != expected_order:
                raise ArithmeticError(("wrong mark order", q, left, right))
    print(f"U_{rank}({q}): {len(classes)} individual values, 64 signed combinations, "
          f"empty and cancelling sums; individual orders {dict(sorted(histogram.items()))}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rank", type=int, choices=(5, 6), default=5)
    parser.add_argument("fields", nargs="*", type=int, help="prime powers (default 2, 3, 4, 5)")
    args = parser.parse_args()
    for field in args.fields or (2, 3, 4, 5):
        if not closed["prime_power"](field):
            parser.error("each field size must be a prime power")
        check(field, args.rank)
