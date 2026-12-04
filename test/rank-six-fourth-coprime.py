"""Compare the invariant-alphabet recovery calculation with the full source relation lattice."""

import argparse
from math import gcd
from pathlib import Path
from random import Random
from runpy import run_path


root = Path(__file__).resolve().parents[1]
fast = run_path(str(root / "tools" / "rank-six-fourth-coprime.py"))
fourth = fast["fourth"]


def check(q, limit):
    _, types, full_recovery = fourth["recovery_data"](q)
    degrees = fourth["third"]["arithmetic"]["orbit_degrees"](q, 6)
    first = {d: degrees.index(d) for d in set(degrees)}
    blocks = [[(degrees[a], a-first[degrees[a]], k) for a,k in t] for t in types]
    correction = blocks.index([(3,0,2)])
    rng = Random(60810+q)
    indices = range(len(types)) if limit >= len(types) else rng.sample(range(len(types)), limit)

    def compare(terms, choices=None):
        free, expected = full_recovery(terms)
        if expected:
            divisor = gcd(expected, q)
            while divisor > 1:
                expected //= divisor
                divisor = gcd(expected, q)
        answer = fast["recovery"](q, [(n, blocks[i]) for n,i in terms], choices)
        if answer != (free, expected):
            raise ArithmeticError((q, terms, choices, answer, (free, expected)))

    for i in indices:
        f, _ = full_recovery([(1, i)])
        compare([(1, i)])
        compare([(1, i), (-f, correction)])
    compare([])
    compare([(4, correction), (-4, correction)], (0, 1))
    for j in range(24):
        a,b = rng.sample(range(len(types)), 2)
        u,v = rng.randrange(-5, 6), rng.randrange(-5, 6)
        f, _ = full_recovery([(u, a), (v, b)])
        # Force different specified labels to exercise the eliminated alphabet
        # even on sparse inputs, whose default chooses absent scalars.
        choices = (j % (q+1), (j+1) % (q+1))
        compare([(u, a), (v, b), (-f, correction)], choices)
    print(f"q={q}: {len(indices)} individual and {len(indices)} free-corrected class orders, "
          "24 signed combinations, empty and cancelling inputs agree with full arithmetic")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("q", nargs="*", type=int, help="prime powers (default 2,3)")
    p.add_argument("--limit", type=int, default=64, help="number of source classes tested per field")
    args = p.parse_args()
    for q in args.q or (2, 3):
        if not fourth["third"]["prime_power"](q) or args.limit < 1:
            p.error("expected prime powers and a positive sample size")
        check(q, args.limit)
