"""Check eight local lifts of the rank-four group mean into rank eight modulo X²."""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path


marks = run_path(str(Path(__file__).with_name("rank-seven-third-marks.py")))
partitions = marks["partitions"]
injection = marks["injection_polynomial"]


# A key lists (orbit degree, original local partition size) at the chosen orbits.
# Each row gives the padded partitions, the lowest Laurent exponent, and the
# coefficients in increasing order. X is specialized to -q only after checking.
LIFTS = {
    ((1, 2),): [
        (((1,)*6,), 0, (1,)),
        (((6,),), -1, (-1, -1, 1)),
        (((3, 3),), -2, (-1, 1)),
        (((5, 1),), -2, (1,))],
    ((1, 3),): [
        (((1,)*7,), -3, (-1, 0, 1, -1)),
        (((7,),), -2, (-1, -1, 1)),
        (((4, 3),), -4, (-1, 1, 1)),
        (((5, 2),), -4, (1,))],
    ((1, 4),): [
        (((1,)*8,), -6, (1, 0, -3, 1, 3, -3, 1, -1)),
        (((8,),), -3, (-1, -1, 2, -1, 1)),
        (((4, 4),), -6, (-1, 1, 2, 0, -2, 1)),
        (((3, 3, 2),), -6, (-1, -1, 1)),
        (((5, 3),), -6, (1,))],
    ((2, 1),): [(((1, 1, 1),), 0, (-1,))],
    ((2, 2),): [
        (((1, 1, 1, 1),), -2, (1, 0, -1)),
        (((4,),), -2, (-1, 0, 1))],
    ((4, 1),): [(((1, 1),), 0, (-1,))],
    ((1, 1), (1, 1)): [
        (((1,)*5, (1,)), 0, (1, 1)),
        (((1,)*4, (1, 1)), 0, (-1, 1)),
        (((1,), (1,)*5), 0, (1,))],
    ((1, 1), (3, 1)): [
        (((1,)*5, (1,)), -1, (-1, 1, 1)),
        (((1, 1), (1, 1)), -1, (1,))],
}


def multiply(left, right):
    result = Counter()
    for i, a in left.items():
        for j, b in right.items():
            result[i+j] += a*b
    return result


def mass(degree, size):
    # [v^size] of (1-v)(1-Xv) or (1-v), modulo X².
    if size == 0:
        return {0: 1}
    if size == 1:
        return {0: -1, 1: -1} if degree == 1 else {0: -1}
    if size == 2 and degree == 1:
        return {1: 1}
    return {}


def profiles(degrees, bound):
    if not degrees:
        yield ()
        return
    d, *other = degrees
    for j in range(bound//d+1):
        for shape, tail in product(partitions(j), profiles(other, bound-d*j)):
            yield (shape,) + tail


def verify(local_sizes, lifts):
    degrees = [d for d, _ in local_sizes]
    target_weight = 4 + sum(d*k for d, k in local_sizes)
    for ambient, _, _ in lifts:
        if len(ambient) != len(degrees) or sum(d*sum(s) for d, s in zip(degrees, ambient)) != target_weight:
            raise ArithmeticError(("wrong padded dimension", local_sizes, ambient))
    tested = 0
    for domains in profiles(degrees, target_weight):
        wanted = {0: 1}
        for (d, k), domain in zip(local_sizes, domains):
            wanted = multiply(wanted, mass(d, k-sum(domain)))
        actual = Counter()
        for ambient, start, coefficients in lifts:
            term = {start+i: value for i, value in enumerate(coefficients)}
            for d, domain, s in zip(degrees, domains, ambient):
                term = multiply(term, injection(domain, s, d))
            actual.update(term)
        actual.subtract(wanted)
        if any(value for i, value in actual.items() if i < 2):
            raise ArithmeticError((local_sizes, domains, actual))
        tested += 1
    return tested


if __name__ == "__main__":
    total = 0
    for local_sizes, lifts in LIFTS.items():
        count = verify(local_sizes, lifts)
        print(f"{local_sizes}: {count} exact Laurent identities on injection types")
        total += count
    print(f"All {total} identities hold before specialization.")
