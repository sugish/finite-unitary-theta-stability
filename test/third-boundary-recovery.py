"""Compare the closed rank-five through rank-seven tests with independent source relations."""

import argparse
from collections import Counter
from pathlib import Path
from random import Random
from runpy import run_path


root = Path(__file__).resolve().parent.parent
closed = run_path(str(root / "tools" / "rank-five-third-recovery.py"))
higher = run_path(str(root / "tools" / "rank-six-third-recovery.py"))
source = run_path(str(root / "tools" / "third-boundary.py"))


def check(q, rank=5):
    factors, classes, direct_order = source["recovery_data"](q, rank)
    m, modulus = q+1, q*q-1
    d = q*q*modulus
    if rank == 5:
        expected = [q*modulus] + [d]*(m*m-2) + [d*(q**4-1)]
    else:
        expected = [n for n, count in higher["invariant_factors"](q, rank) for _ in range(count)]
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
        marked = [(c, blocks[i]) for c, i in terms]
        if rank == 5:
            actual = closed["recovery"](q, marked)[0]
        else:
            actual = higher["recovery"](q, marked, rank)[0]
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
    if rank == 6 and histogram != {q*q*(q**4-1): len(classes)}:
        raise ArithmeticError(("rank-six single-class orders", histogram))
    if rank in (6, 7):
        # These consecutive differences isolate a scalar mark, a Jordan
        # two-box mark, and two equal profiles on different source classes.
        inventory = closed["orbit_inventory"](q, rank)
        by_class = {tuple(sorted(t)): i for i, t in enumerate(blocks)}
        witnesses = [f"{rank}.0:1", f"1.1:1,{rank-1}.0:1", f"1.1:2,{rank-2}.0:1", f"1.1:{rank}"]
        ids = [by_class[tuple(sorted(closed["parse_class"](t, inventory)))] for t in witnesses]
        if rank == 7:
            required = [q**4-1, q*(q**4-1), q*q*(q**4-1), q*q*(q**4-1)]
            if [compare([(1, i)]) for i in ids] != required:
                raise ArithmeticError(("rank-seven individual witnesses", q))
        for left, right, expected_order in zip(ids, ids[1:], [q*modulus, d, 1]):
            if compare([(-1, left), (1, right)]) != expected_order:
                raise ArithmeticError(("wrong mark order", q, left, right))
    print(f"U_{rank}({q}): {len(classes)} individual values, 64 signed combinations, "
          f"empty and cancelling sums; individual orders {dict(sorted(histogram.items()))}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rank", type=int, choices=(5, 6, 7), default=5)
    parser.add_argument("fields", nargs="*", type=int, help="prime powers (default through 4 in rank 7, else 5)")
    args = parser.parse_args()
    for field in args.fields or ((2, 3, 4) if args.rank == 7 else (2, 3, 4, 5)):
        if not closed["prime_power"](field):
            parser.error("each field size must be a prime power")
        check(field, args.rank)
