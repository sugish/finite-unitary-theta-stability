"""Test integer character-value recovery from U_r(q) to U_(2r-2)(q) for r=3,4."""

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


def parse_profile(text, rank=3):
    if text == "none":
        return {}
    profile = {}
    valid_counts = {str(n) for n in range(rank + 1)}
    for entry in text.split(","):
        label, equals, count = entry.partition("=")
        label = label.strip()
        if not equals or not label or count.strip() not in valid_counts:
            raise ValueError(f"invalid profile entry {entry!r}, expected LABEL=COUNT with 0 <= COUNT <= {rank}")
        if label in profile:
            raise ValueError(f"repeated label {label!r} in profile {text!r}")
        profile[label] = int(count)
    if sum(profile.values()) > rank:
        raise ValueError(f"profile {text!r} has more than {rank} scalar Jordan blocks")
    return profile


def recovery(q, terms, rank=3):
    if rank not in (3, 4):
        raise ValueError("supported source ranks are 3 and 4")
    base = 0
    totals = {}
    for coefficient, profile in terms:
        class_base = 1
        for label, blocks in profile.items():
            t = (1 - (-q)**blocks) // (q+1)
            class_base -= t
            totals[label] = totals.get(label, 0) + coefficient*t
        base += coefficient*class_base
    if len(totals) > q+1:
        raise ValueError(f"found {len(totals)} distinct scalar labels, but U_1({q}) has {q+1}")

    modulus = q**(rank-2)*(q*q - 1)
    # Any unmentioned label has coefficient zero. With every label present
    # the reference must be an actual coefficient, possibly nonzero.
    reference = 0 if len(totals) < q+1 else next(iter(totals.values()))
    common = modulus
    for value in totals.values():
        common = gcd(common, value - reference)
    if rank == 4:
        common = gcd(common, base)
    multiplier = None if rank == 3 and base else modulus // common
    return base, totals, multiplier


def main(fixed_rank=None):
    parser = argparse.ArgumentParser(
        description=__doc__,
        epilog="Use the same scalar labels across all terms. The profile describes the actual source class.")
    if fixed_rank is None:
        parser.add_argument("rank", type=int, choices=(3, 4), help="source rank")
    parser.add_argument("q", type=int, help="prime power, with the Hermitian space over F_(q^2)")
    parser.add_argument("--term", action="append", nargs=2, default=[],
                        metavar=("COEFFICIENT", "PROFILE"),
                        help="integer coefficient and scalar Jordan block counts for the actual "
                             "source class C, e.g. a=2,b=1 or none. Reuse the same scalar labels "
                             "across terms. Unlisted counts are zero.")
    args = parser.parse_args()
    rank = args.rank if fixed_rank is None else fixed_rank
    if not prime_power(args.q):
        parser.error("q must be a prime power of at least two")
    try:
        terms = [(int(c), parse_profile(profile, rank)) for c, profile in args.term]
        base, totals, multiplier = recovery(args.q, terms, rank)
    except ValueError as error:
        parser.error(str(error))
    modulus = args.q**(rank-2) * (args.q**2 - 1)
    if rank == 3:
        print(f"free coefficient K = {base}")
    else:
        print(f"K modulo {modulus} = {base % modulus}")
    print(f"scalar coefficients modulo D = {modulus} (up to a common shift)")
    for label, value in sorted(totals.items()):
        print(f"  {label} = {value % modulus}")
    if len(totals) < args.q+1:
        print(f"  unmentioned labels ({args.q + 1 - len(totals)}) = 0")
    print("recoverable for every ordinary character =", "yes" if multiplier == 1 else "no")
    print("least positive multiplier =", "none" if multiplier is None else multiplier)


if __name__ == "__main__":
    main()
