"""Check the local equations for the rank-four lower bound over Z[t]/(t^4)."""

from collections import Counter
from itertools import product


def monomial(k):
    return tuple(int(i == k) for i in range(4))


ONE = monomial(0)
T = monomial(1)
ZERO = (0, 0, 0, 0)


def subtract(left, right):
    return tuple(a-b for a, b in zip(left, right))


def multiply(left, right):
    return tuple(sum(left[j]*right[i-j] for j in range(i+1)) for i in range(4))


def injections(domain, target, degree=1):
    """Count injective homomorphisms of nilpotent modules at X=t^degree.

    Choose independent images of the socle generators in descending block
    lengths j. A target with h blocks of length >=j admits X^h images for
    that socle generator. The span of the images already chosen is forbidden.
    Each allowed set of images has the same number of lifts to a homomorphism.
    """
    dimension = sum(min(i, j) for i in domain for j in target)
    polynomial = ONE
    chosen = 0
    for length, count in sorted(Counter(domain).items(), reverse=True):
        height = sum(j >= length for j in target)
        if chosen + count > height:
            return ZERO
        dimension -= count * height
        for _ in range(count):
            choices = subtract(monomial(degree*height), monomial(degree*chosen))
            polynomial = multiply(polynomial, choices)
            chosen += 1
    if dimension < 0:
        raise ArithmeticError("negative dimension of the lifting fiber")
    return multiply(monomial(degree*dimension), polynomial)


def partitions(n, largest):
    if not n:
        yield ()
    for k in range(1, min(largest, n)+1):
        for tail in partitions(n-k, k):
            yield (k,) + tail


def equal_mod(actual, expected, exponent, label):
    if actual[:exponent] != expected[:exponent]:
        raise ArithmeticError(f"{label}: {actual} differs from {expected} modulo t^{exponent}")


def main():
    types = [p for n in range(5) for p in partitions(n, n)]
    m = subtract(ONE, T)
    minus_m = subtract(ZERO, m)
    # Each coordinate below is the coefficient multiplying a single unknown
    # Hall-generator coefficient in the arbitrary relation.
    scalar = {(): ONE, (1,): subtract(ZERO, ONE), (1, 1): T}
    block = {(): ONE, (1,): minus_m, (2,): multiply(T, minus_m),
             (3,): multiply(monomial(2), minus_m)}
    difference = {(2,): monomial(3), (3,): subtract(ZERO, monomial(3))}
    for p in types:
        equal_mod(injections(p, (1, 1, 1, 1)), scalar.get(p, ZERO), 3, ("1111", p))
        equal_mod(injections(p, (4,)), block.get(p, ZERO), 3, ("4", p))
        change = subtract(injections(p, (3, 1)), injections(p, (2, 2)))
        equal_mod(change, difference.get(p, ZERO), 4, ("31 minus 22", p))

    # Distinct scalar eigenvalues, with one cyclic block at each eigenvalue.
    expected = {((), ()): ONE, ((1,), ()): minus_m, ((), (1,)): minus_m,
                ((1,), (1,)): multiply(m, m)}
    semisimple31 = {((), ()): ONE, ((1,), ()): subtract(ZERO, ONE), ((), (1,)): minus_m,
                    ((1, 1), ()): T, ((1,), (1,)): m, ((1, 1), (1,)): subtract(ZERO, T)}
    semisimple22 = {((), ()): ONE, ((1,), ()): subtract(ZERO, ONE),
                    ((), (1,)): subtract(ZERO, ONE), ((1,), (1,)): ONE,
                    ((1, 1), ()): T, ((), (1, 1)): T, ((1, 1), (1,)): subtract(ZERO, T),
                    ((1,), (1, 1)): subtract(ZERO, T)}
    mixed = [(p, s) for p, s in product(types, repeat=2) if sum(p)+sum(s) <= 4]
    for p, s in mixed:
        a = multiply(injections(p, (3,)), injections(s, (1,)))
        b = multiply(injections(p, (1,)), injections(s, (3,)))
        c = multiply(injections(p, (2,)), injections(s, (2,)))
        total = tuple(x + y - z for x, y, z in zip(a, b, c))
        equal_mod(total, expected.get((p, s), ZERO), 2, ("mixed", p, s))
        value31 = multiply(injections(p, (1, 1, 1)), injections(s, (1,)))
        value22 = multiply(injections(p, (1, 1)), injections(s, (1, 1)))
        equal_mod(value31, semisimple31.get((p, s), ZERO), 2, ("semisimple 3+1", p, s))
        equal_mod(value22, semisimple22.get((p, s), ZERO), 2, ("semisimple 2+2", p, s))

    degree_two = {(): ONE, (1,): subtract(ZERO, ONE)}
    for p in types:
        if sum(p) <= 2:
            equal_mod(injections(p, (2,), degree=2), degree_two.get(p, ZERO),
                      2, ("degree-two orbit", p))
    print(f"Rank 4: checked {len(types)} one-label and {len(mixed)} two-label coefficients,"
          " and all degree-two-orbit coefficients, as truncated integer polynomials.")


if __name__ == "__main__":
    main()
