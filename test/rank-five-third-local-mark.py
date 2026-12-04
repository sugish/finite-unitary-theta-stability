"""Verify the single degree-two orbit detector by integer Laurent coefficients."""

from collections import defaultdict
from functools import cache


# The list for a source of weight k starts at X^(-k(k-1)/2).
# Each key gives its partitions at the scalar and the degree-two orbit.
WEIGHTS = {
    ((1, 1), ()): (-1, 0, 0),
    ((2,), ()): (1, 1, 0),
    ((), (1,)): (0, -1, 0),
    ((1, 1, 1), ()): (1, 1, 1, -1, -1),
    ((2, 1), ()): (-1, -2, -2, 0, 0),
    ((3,), ()): (0, 1, 1, 0, 0),
    ((1,), (1,)): (0, 0, 0, 1, 1),
    ((1, 1, 1, 1), ()): (-1, -1, -3, 1, 2, 0, -1, 1),
    ((2, 1, 1), ()): (1, 2, 5, 3, -1, 0, 0, 0),
    ((2, 2), ()): (0, -1, -1, -3, 0, 0, 0, 0),
    ((3, 1), ()): (0, 0, -1, -2, -2, 0, 0, 0),
    ((4,), ()): (0, 0, 0, 1, 1, 0, 0, 0),
    ((1, 1), (1,)): (0, 0, 0, 0, 0, 0, -1, -1),
    ((), (1, 1)): (0, 0, 0, 0, 1, 0, 2, 0),
    ((), (2,)): (0, 0, 0, 0, -1, 0, 0, 0),
    ((1, 1, 1, 1, 1), ()): (1, 1, 3, -2, -1, -2, -2, -2, 0, 0, 1, 1),
    ((2, 1, 1, 1), ()): (-1, -2, -5, -3, -1, 3, 3, 4, 0, 0, 0, 0),
    ((2, 2, 1), ()): (0, 1, 2, 5, 2, -1, 0, 0, 0, 0, 0, 0),
    ((3, 1, 1), ()): (0, 0, 0, 1, 2, 5, 0, -1, 0, 0, 0, 0),
    ((3, 2), ()): (0, 0, 0, -1, -2, -4, 0, 0, 0, 0, 0, 0),
    ((4, 1), ()): (0, 0, 0, 0, 0, -1, -2, -2, 0, 0, 0, 0),
    ((5,), ()): (0, 0, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0),
    ((1, 1, 1), (1,)): (0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, -1),
    ((1,), (1, 1)): (0, 0, 0, 0, 0, 0, 0, 0, -1, -1, -2, 0),
    ((1,), (2,)): (0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 0),
}


@cache
def partitions(size, bound=7):
    if size == 0:
        return ((),)
    return tuple((j,) + rest for j in range(1, min(size, bound) + 1)
                 for rest in partitions(size - j, j))


def profiles(weight):
    return [(a, b) for j in range(weight // 2 + 1)
            for a in partitions(weight - 2*j) for b in partitions(j)]


@cache
def subgroup(ambient, sub, degree):
    """Constant and linear coefficients of B[ambient, sub](X^degree)."""
    if len(sub) > len(ambient) or any(v > w for v, w in zip(sub, ambient)):
        return (0, 0)
    exponent, linear = 0, 0
    for j in range(1, max(ambient, default=0) + 1):
        a = sum(v >= j for v in ambient)
        b = sum(v >= j for v in sub)
        c = sum(v > j for v in sub)
        exponent += c*(a-b)
        # The Gaussian [a-c choose b-c] has a linear term iff the
        # corresponding rectangle has both sides positive.
        linear += int(0 < b-c < a-c)
    if degree*exponent == 1:
        return (0, 1)
    if exponent:
        return (0, 0)
    return (1, linear if degree == 1 else 0)


def multiply(left, right):
    """Multiply in Z[X,u]/(X^2,u^6), storing (u-degree, X-degree)."""
    result = defaultdict(int)
    for (i, a), v in left.items():
        for (j, b), w in right.items():
            if i+j <= 5 and a+b < 2:
                result[i+j, a+b] += v*w
    return result


def add(left, right, sign=1):
    result = defaultdict(int, left)
    for term, value in right.items():
        result[term] += sign*value
    return result


def enumerators(ambient, degree):
    total, marked = defaultdict(int), defaultdict(int)
    for n in range(sum(ambient) + 1):
        for sub in partitions(n):
            weight = {(degree*n, j): v for j, v in enumerate(subgroup(ambient, sub, degree))}
            total = add(total, weight)
            if degree == 2:
                count = {(0, j): v for j, v in enumerate(subgroup(sub, (1,), degree))}
            else:
                jordan = {(0, j): v for j, v in enumerate(subgroup(sub, (2,), degree))}
                plane = {(0, j): v for j, v in enumerate(subgroup(sub, (1, 1), degree))}
                count = add(jordan, multiply({(0, 0): 1, (0, 1): -1}, plane))
            marked = add(marked, multiply(weight, count))
    return total, marked


def expected(target):
    b, p = target
    scalar, scalar_mark = enumerators(b, 1)
    quadratic, quadratic_mark = enumerators(p, 2)
    marks = add(multiply(scalar, quadratic_mark), multiply(quadratic, scalar_mark), -1)
    one_minus_u2 = {(0, 0): 1, (2, 0): -1}
    scalar_mass = {(0, 0): 1, (1, 0): -1, (1, 1): -1, (2, 1): 1}
    return multiply(multiply(multiply(one_minus_u2, one_minus_u2), scalar_mass), marks)


def verify():
    total = 0
    for n in range(8):
        for target in profiles(n):
            rhs = expected(target)
            for k in range(6):
                lhs = defaultdict(int)
                lower = -k*(k-1)//2
                for source in profiles(k):
                    exponent = sum(d*min(x, y) for d, s, t in zip((1, 2), source, target)
                                   for x in s for y in t)
                    for j, v in enumerate(WEIGHTS.get(source, ()), lower):
                        lhs[exponent+j] += v
                for j in range(lower, 2):
                    if lhs[j] != rhs.get((k, j), 0):
                        raise ArithmeticError((target, k, j, lhs[j], rhs.get((k, j), 0)))
                total += 1
    print(f"{total} local profile/weight identities through X^1; all Laurent poles cancel")


if __name__ == "__main__":
    verify()
