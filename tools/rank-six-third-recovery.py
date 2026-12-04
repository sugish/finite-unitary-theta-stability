"""Closed integral character recovery test from U_6(q) to U_9(q)."""

import argparse
from math import gcd, lcm
from pathlib import Path
from runpy import run_path


marks = run_path(str(Path(__file__).with_name("rank-five-third-recovery.py")))


def invariant_factors(q):
    """The three nontrivial invariant factors, with their multiplicities."""
    m, modulus = q+1, q*q-1
    return [(q*modulus, m), (q*q*modulus, q*m-1), (q*q*(q**4-1), 1)]


def recovery(q, terms):
    """Return the least multiplier and its three coordinate contributions."""
    total, totals = marks["mark_totals"](q, terms)
    common, simple, quadratic = marks["reduced_coordinates"](q, totals)
    small, middle, largest = (d for d, _ in invariant_factors(q))
    orders = (largest//gcd(largest, total), small//gcd(small, common, simple),
              middle//gcd(middle, quadratic))
    return lcm(*orders), orders


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("q", type=int, help="prime power")
    parser.add_argument("--term", nargs=2, action="append", default=[],
                        metavar=("COEFFICIENT", "CLASS"),
                        help="signed coefficient and inverse-orbit blocks degree.label:length, "
                             "e.g. 1.0:2,4.0:1; reuse labels across the terms")
    args = parser.parse_args()
    if not marks["prime_power"](args.q):
        parser.error("q must be a prime power")
    inventory = marks["orbit_inventory"](args.q, 6)
    try:
        terms = [(int(n), marks["parse_class"](t, inventory)) for n, t in args.term]
    except ValueError as error:
        parser.error(str(error))
    print("invariant factor multiplicities:", dict(invariant_factors(args.q)))
    if terms:
        order, parts = recovery(args.q, terms)
        print(f"orders on the total, scalar and two-box coordinates: {parts}")
        print(f"least uniform multiplier = {order}; integrally recoverable = {order == 1}")
