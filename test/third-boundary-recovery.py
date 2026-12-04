"""Compare the closed rank-five test with the independent source-relation calculation."""

from collections import Counter
from pathlib import Path
from random import Random
from runpy import run_path


root = Path(__file__).resolve().parent.parent
closed = run_path(str(root / "tools" / "rank-five-third-recovery.py"))
source = run_path(str(root / "tools" / "third-boundary.py"))


def check(q):
    factors, classes, direct_order = source["recovery_data"](q, 5)
    m, modulus = q+1, q*q-1
    d = q*q*modulus
    expected = [q*modulus] + [d]*(m*m-2) + [d*(q**4-1)]
    if factors != expected:
        raise ArithmeticError(f"unexpected source invariant factors at q={q}")
    degrees = source["arithmetic"]["orbit_degrees"](q, 5)
    seen, labels = Counter(), []
    for degree in degrees:
        labels.append((degree, seen[degree]))
        seen[degree] += 1
    blocks = [[(*labels[i], length) for i, length in t] for t in classes]
    histogram = Counter()

    def compare(terms):
        actual = closed["recovery"](q, [(c, blocks[i]) for c, i in terms])[0]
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
    print(f"q={q}: {len(classes)} individual values, 64 signed combinations, "
          f"empty and cancelling sums; individual orders {dict(sorted(histogram.items()))}")


if __name__ == "__main__":
    for field in (2, 3, 4, 5):
        check(field)
