"""Test class-value recovery from the U_3(q) to U_4(q) theta lift."""

import argparse
from math import gcd, isqrt


def prime_power(q):
    if q < 2:
        return False
    divisor = 2
    bound = isqrt(q)
    while divisor <= bound:
        if q % divisor == 0:
            # The least divisor greater than one is prime.
            while q % divisor == 0:
                q //= divisor
            return q == 1
        divisor = 3 if divisor == 2 else divisor + 2
    return True


def parse_profile(text):
    if text == "none":
        return {}
    profile = {}
    for entry in text.split(","):
        label, equals, count = entry.partition("=")
        label = label.strip()
        if not equals or not label or count.strip() not in ("0", "1", "2", "3"):
            raise ValueError(f"invalid profile entry {entry!r}, expected LABEL=0, 1, 2 or 3")
        if label in profile:
            raise ValueError(f"repeated label {label!r} in profile {text!r}")
        profile[label] = int(count)
    if sum(profile.values()) > 3:
        raise ValueError(f"profile {text!r} has more than three scalar Jordan blocks")
    return profile


def recovery(q, terms):
    free = 0
    totals = {}
    for coefficient, profile in terms:
        class_free = 1
        for label, blocks in profile.items():
            t = (1 - (-q)**blocks) // (q+1)
            class_free -= t
            totals[label] = totals.get(label, 0) + coefficient*t
        free += coefficient*class_free
    if len(totals) > q+1:
        raise ValueError(f"found {len(totals)} distinct scalar labels, but U_1({q}) has {q+1}")

    modulus = q*(q*q - 1)
    # Any unmentioned label has coefficient zero. With every label present
    # the reference must be an actual coefficient, possibly nonzero.
    reference = 0 if len(totals) < q+1 else next(iter(totals.values()))
    common = modulus
    for value in totals.values():
        common = gcd(common, value - reference)
    multiplier = None if free else modulus // common
    return free, totals, multiplier


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        epilog="Example: python tools/rank-three-recovery.py 3 --term 1 a=1 --term -1 b=1")
    parser.add_argument("q", type=int, help="prime power, with the Hermitian space over F_(q^2)")
    parser.add_argument("--term", action="append", nargs=2, default=[],
                        metavar=("COEFFICIENT", "PROFILE"),
                        help="integer coefficient and scalar Jordan block counts for the actual "
                             "source class C, e.g. a=2,b=1 or none. Reuse the same scalar labels "
                             "across terms. Unlisted counts are zero.")
    args = parser.parse_args()
    if not prime_power(args.q):
        parser.error("q must be a prime power of at least two")
    try:
        terms = [(int(c), parse_profile(profile)) for c, profile in args.term]
        free, totals, multiplier = recovery(args.q, terms)
    except ValueError as error:
        parser.error(str(error))
    modulus = args.q * (args.q**2 - 1)
    print(f"free coefficient K = {free}")
    print(f"scalar coefficients modulo D = {modulus} (up to a common shift)")
    for label, value in sorted(totals.items()):
        print(f"  {label} = {value % modulus}")
    if len(totals) < args.q+1:
        print(f"  unmentioned labels ({args.q + 1 - len(totals)}) = 0")
    print("recoverable for every ordinary character =", "yes" if multiplier == 1 else "no")
    print("least positive multiplier =", "none" if multiplier is None else multiplier)


if __name__ == "__main__":
    main()
