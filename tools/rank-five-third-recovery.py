"""Closed rank-five recovery test for U_5(q) to U_7(q), using only the supplied classes."""

import argparse
from collections import Counter, defaultdict
from itertools import combinations
from math import gcd, lcm
from pathlib import Path
from runpy import run_path


prime_power = run_path(str(Path(__file__).with_name("second-boundary-recovery.py")))["prime_power"]


def orbit_inventory(q, rank=5):
    counts = {}
    for d in range(1, rank + 1):
        fixed = q**d - (-1)**d
        counts[d] = (fixed - sum(j*n for j, n in counts.items() if d % j == 0)) // d
    return counts


def parse_class(text, inventory):
    """A block d.i:k has orbit degree d, zero-based label i and Jordan length k."""
    blocks = []
    rank = max(inventory)
    for entry in text.split(","):
        orbit, colon, length = entry.partition(":")
        degree, dot, label = orbit.partition(".")
        if not (colon and dot and all(field.isascii() and field.isdecimal()
                                      for field in (degree, label, length))):
            raise ValueError(f"invalid block {entry!r}, expected degree.label:length")
        d, i, k = int(degree), int(label), int(length)
        if d not in inventory or i >= inventory[d] or not 1 <= k <= rank:
            raise ValueError(f"invalid orbit or block length in {entry!r}")
        blocks.append((d, i, k))
    if sum(d*k for d, _, k in blocks) != rank:
        raise ValueError(f"the class {text!r} must have total weight {rank}")
    return blocks


def signed_marks(q, blocks):
    by_orbit = defaultdict(list)
    for d, i, length in blocks:
        by_orbit[d, i].append(length)
    x = -q
    simple, jordan, double, mixed, quadratic = {}, {}, {}, {}, {}
    for (degree, i), lengths in by_orbit.items():
        n = len(lengths)
        if degree == 2:
            quadratic[i] = (q**(2*n) - 1) // (q*q - 1)
        if degree == 1:
            simple[i] = (x**n - 1) // (x - 1)
            long = sum(k >= 2 for k in lengths)
            jordan[i] = (x**(n+long) - x**n) // (x*(x-1))
            double[i] = ((x**n-1)*(x**(n-1)-1) // ((x*x-1)*(x-1))) if n >= 2 else 0
    for i, j in combinations(sorted(simple), 2):
        mixed[i, j] = simple[i]*simple[j]
    return simple, jordan, double, mixed, quadratic


def mark_totals(q, terms):
    totals = [Counter() for _ in range(5)]
    total = 0
    for coefficient, blocks in terms:
        total += coefficient
        for dest, values in zip(totals, signed_marks(q, blocks)):
            for key, value in values.items():
                dest[key] += coefficient*value
    return total, totals


def reduced_coordinates(q, totals):
    """Return the u coordinate and the gcds of the remaining one- and two-box marks."""
    m = q+1
    simple, jordan, double, mixed, quadratic = totals

    # Omit the simple and length-two Jordan coordinates at scalar 0.
    # Eliminate the scalar doubles first. Each mixed coordinate ij then
    # receives q times the sum of the two eliminated coefficients at i,j.
    base_y = simple[0] + q*m*double[0]
    base_z = jordan[0] + m*double[0]
    u = m*(base_z-base_y)
    scalar_gcd = quadratic_gcd = 0
    labels = set(simple) | {0}
    # Untouched scalars have the same coefficients. Two representatives
    # cover both mixed pairs on untouched scalars and pairs with one used.
    missing = (i for i in range(m) if i not in labels)
    representatives = sorted(labels | {i for _, i in zip(range(2), missing)})
    for i in representatives:
        if i != 0:
            scalar_gcd = gcd(scalar_gcd, simple[i] + q*m*double[i] - base_y)
            quadratic_gcd = gcd(quadratic_gcd, jordan[i] + m*double[i] - base_z)
    for i, j in combinations(representatives, 2):
        quadratic_gcd = gcd(quadratic_gcd, mixed[i, j] + q*(double[i]+double[j]) - base_z)
    for value in quadratic.values():
        quadratic_gcd = gcd(quadratic_gcd, value-base_z)
    if len(quadratic) < (q-2)*m//2:
        quadratic_gcd = gcd(quadratic_gcd, base_z)
    return u, scalar_gcd, quadratic_gcd


def recovery(q, terms):
    """Return the full, characteristic, and prime-to-characteristic least multipliers."""
    m, modulus, prime_to_q_factor = q+1, q*q-1, q**4-1
    total, totals = mark_totals(q, terms)
    u, scalar_gcd, quadratic_gcd = reduced_coordinates(q, totals)
    simple, jordan, double, mixed, quadratic = totals
    x = total + u
    other = gcd(u, scalar_gcd, quadratic_gcd)

    # The last congruence is most directly evaluated before elimination.
    a = q*q+1
    weight_two = sum(sum(v.values()) for v in (jordan, double, mixed, quadratic))
    t = q*q*total + a*(weight_two-sum(simple.values()))
    t -= prime_to_q_factor*(jordan[0] + m*double[0])
    characteristic = lcm(q//gcd(q, x), q*q//gcd(q*q, other))
    longest = modulus*prime_to_q_factor
    coprime = lcm(modulus//gcd(modulus, x, other), longest//gcd(longest, t))
    return characteristic*coprime, characteristic, coprime


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("q", type=int, help="prime power")
    parser.add_argument("--term", nargs=2, action="append", default=[],
                        metavar=("COEFFICIENT", "CLASS"),
                        help="signed coefficient and comma-separated inverse-orbit blocks, "
                             "e.g. 1.0:2,3.0:1; use the same labels in all terms")
    args = parser.parse_args()
    if not prime_power(args.q):
        parser.error("q must be a prime power")
    inventory = orbit_inventory(args.q)
    try:
        terms = [(int(c), parse_class(t, inventory)) for c, t in args.term]
        order, characteristic, coprime = recovery(args.q, terms)
    except ValueError as error:
        parser.error(str(error))
    q = args.q
    common = q*q-1
    d = q*q*common
    print(f"nontrivial invariant factors: {q*common}, {d} repeated {(q+1)**2-2} times, "
          f"{d*(q**4-1)}")
    if terms:
        print(f"characteristic part {characteristic}; prime-to-characteristic part {coprime}")
        print(f"least uniform multiplier = {order}; integrally recoverable = {order == 1}")
