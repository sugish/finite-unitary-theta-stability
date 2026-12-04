"""Closed integral character recovery at the third boundary in every source rank >= 6."""

import argparse
from math import gcd, lcm
from pathlib import Path
from runpy import run_path


marks = run_path(str(Path(__file__).with_name("rank-five-third-recovery.py")))


def invariant_factors(q, rank=6):
    """Return nontrivial Smith factors in divisibility order, with multiplicities."""
    m, modulus = q+1, q*q-1
    if rank < 6:
        raise ValueError("the closed formula requires source rank at least 6")
    if rank in (6, 8):
        return [(q*modulus, m), (q*q*modulus, q*m-1), (q*q*(q**4-1), 1)]
    return [(modulus, 1), (q*modulus, m), (q*q*modulus, q*m-2), (q*q*(q**4-1), 1)]


def recovery(q, terms, rank=6):
    """Return the least multiplier and its three coordinate contributions."""
    if rank < 6:
        raise ValueError("the closed formula requires source rank at least 6")
    total, totals = marks["mark_totals"](q, terms)
    common, simple, quadratic = marks["reduced_coordinates"](q, totals)
    scalar_order = q*(q*q-1)
    quadratic_order = q*scalar_order
    total_order = (q*q if rank in (6, 8) else 1)*(q**4-1)
    orders = (total_order//gcd(total_order, total), scalar_order//gcd(scalar_order, common, simple),
              quadratic_order//gcd(quadratic_order, quadratic))
    return lcm(*orders), orders


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("q", type=int, help="prime power")
    parser.add_argument("--rank", type=int, default=6, help="source rank, at least 6 (default 6)")
    parser.add_argument("--term", nargs=2, action="append", default=[],
                        metavar=("COEFFICIENT", "CLASS"),
                        help="signed coefficient and inverse-orbit blocks degree.label:length, "
                             "e.g. 1.0:2,4.0:1; reuse labels across the terms")
    args = parser.parse_args()
    if not marks["prime_power"](args.q):
        parser.error("q must be a prime power")
    if args.rank < 6:
        parser.error("source rank must be at least 6")
    inventory = marks["orbit_inventory"](args.q, args.rank)
    try:
        terms = [(int(n), marks["parse_class"](t, inventory)) for n, t in args.term]
    except ValueError as error:
        parser.error(str(error))
    print("invariant factor multiplicities:", dict(invariant_factors(args.q, args.rank)))
    if terms:
        order, parts = recovery(args.q, terms, args.rank)
        print(f"orders on the total, scalar and two-box coordinates: {parts}")
        print(f"least uniform multiplier = {order}; integrally recoverable = {order == 1}")
