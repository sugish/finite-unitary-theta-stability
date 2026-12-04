"""Verify the rank-two mean lifted to rank six by local polynomial identities."""

from collections import Counter
from functools import cache


@cache
def partitions(n, limit=9):
    if n == 0:
        return ((),)
    return tuple((i,) + tail for i in range(1, min(n, limit) + 1)
                 for tail in partitions(n-i, i))


def exponent(source, target):
    return sum(min(u, v) for u in source for v in target)


def add_shift(dest, coeffs, shift):
    for j, value in enumerate(coeffs):
        dest[shift+j] += value


def check_scalar(target):
    # Clear X^2 and the unit (X-1)^2(X+1), then check through degree three.
    lifted = Counter()
    for source, weight in [((6,), (0, -1, -1, 1)), ((5, 1), (1, 1, 1)), ((4, 2), (-1,))]:
        add_shift(lifted, weight, exponent(source, target))
    left = Counter()
    unit = (1, -1, -1, 1)
    for degree, value in lifted.items():
        add_shift(left, [value*x for x in unit], degree)

    exact = Counter()
    k = len(target)
    long = sum(i >= 2 for i in target)
    add_shift(exact, (-1, 0, 1), k+long+1)
    add_shift(exact, (1,), 2*k+1)
    residue = {(): (0, 1), (1,): (-1,), (1, 1): (0, -1)}.get(target, ())
    expected = Counter()
    for i, value in enumerate(residue):
        add_shift(expected, [value*x for x in unit], 2+i)
    if any(left[i] != exact[i] or left[i] != expected[i] for i in range(4)):
        raise ArithmeticError(("pure scalar", target))


def check_mixed(a, b):
    left = Counter()
    for s, t, sign in [((1,), (4, 1), 1), ((4, 1), (1,), 1), ((2, 1), (2, 1), -1)]:
        left[exponent(s, a) + exponent(t, b)] += sign
    actual = len(a)+len(b)
    if any(left[i] != int(actual == i) for i in (0, 1)):
        raise ArithmeticError(("mixed scalars", a, b))


def main():
    scalar = mixed = quadratic = 0
    for n in range(10):
        for t in partitions(n):
            check_scalar(t)
            scalar += 1
            if 2*n <= 9:
                if min(2*exponent((3,), t), 2) != min(2*len(t), 2):
                    raise ArithmeticError(("quadratic orbit", t))
                quadratic += 1
        for j in range(n+1):
            for a in partitions(j):
                for b in partitions(n-j):
                    check_mixed(a, b)
                    mixed += 1
    print(f"Local target profiles through weight nine: {scalar} pure scalar, "
          f"{mixed} ordered mixed-scalar, {quadratic} quadratic. All residues match modulo X^2.")


if __name__ == "__main__":
    main()
