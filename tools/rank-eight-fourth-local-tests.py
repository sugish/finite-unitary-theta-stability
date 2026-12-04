"""Classwise defining-characteristic recovery for the fourth boundary in rank eight."""

from collections import Counter
from math import gcd, lcm
from pathlib import Path
from runpy import run_path


here = Path(__file__).resolve().parent
hall = run_path(str(here / "rank-six-fourth-local-tests.py"))
triangle = run_path(str(here / "rank-seven-fourth-triangle.py"))["cube_order"]
quartic = run_path(str(here / "rank-eight-fourth-common.py"))["quartic_order"]
third_order = hall["rank_six"]["recovery"]


def single_order(q, blocks):
    """Only occupied scalars and scalars with at least two blocks affect one value."""
    counts = Counter(i for d, i, _ in blocks if d == 1)
    repeated = sum(k >= 2 for k in counts.values())
    return q**4 // gcd(q**2, 1 - len(counts) + q*repeated)


def local_orders(q, terms):
    """Return the orders in the short, square, triangle and common quartic tests."""
    totals = Counter()
    for n, blocks in terms:
        totals[tuple(sorted(blocks))] += n
    terms = [(n, blocks) for blocks, n in totals.items() if n]
    short_value = sum(n for n, blocks in terms
                      if [k for d, i, k in blocks if (d, i) == (1, 0)] == [1])
    short = q // gcd(q, short_value)
    scalar_labels = {0} | {i for _, blocks in terms for d, i, _ in blocks if d == 1}
    # Unoccupied labels give identical multiplication and removal tests.
    absent = next((i for i in range(q+1) if i not in scalar_labels), None)
    if absent is not None:
        scalar_labels.add(absent)
    square = 1
    baseline = Counter()
    for n, blocks in terms:
        for smaller, number in hall["remove_line"](q, blocks, 0).items():
            baseline[smaller] -= n*number
    for a in scalar_labels:
        products = [(n*(-q)**sum((d, i) == (1, a) for d, i, _ in blocks), blocks)
                    for n, blocks in terms]
        order, _ = third_order(q, products, rank=8)
        square = lcm(square, gcd(q*q, order))
        if a and square < q*q:
            quotients = baseline.copy()
            for n, blocks in terms:
                for smaller, number in hall["remove_line"](q, blocks, a).items():
                    quotients[smaller] += n*number
            order, _ = third_order(q, [(n, t) for t, n in quotients.items() if n], rank=7)
            square = lcm(square, gcd(q*q, order))
        if square == q*q:
            break
    return short, square, triangle(q, terms), quartic(q, terms)
