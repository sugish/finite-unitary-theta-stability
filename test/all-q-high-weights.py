"""Check the high-rank proof on all class types in six small cases (Python 3.10+)."""

from collections import Counter, defaultdict
from functools import cache
from pathlib import Path
from runpy import run_path


# Reuse only the conjugacy-type enumeration and raw Weil columns. The Hall
# coefficients and the comparison with the weight-two complement are computed here.
weil = run_path(str(Path(__file__).with_name("all-q-boundary.py")))
orbit_degrees = weil["orbit_degrees"]
class_types = weil["class_types"]
column_function = weil["column_function"]


def codimension_one_coefficient(q, degrees, target):
    """Sum B_{target,tau} over all places to remove one partition box."""
    blocks = defaultdict(Counter)
    for orbit, size in target:
        if degrees[orbit] == 1:
            blocks[orbit][size] += 1

    X = -q
    total = 0
    for multiplicities in blocks.values():
        for size, count in multiplicities.items():
            # The subgroup formula for this corner is X^(# longer blocks)
            # times the Gaussian binomial [count choose 1]_X.
            longer = sum(n for j, n in multiplicities.items() if j > size)
            total += X**longer * sum(X**i for i in range(count))
    return total


def check_top_weights(q, r, degrees, levels):
    long_orbit = degrees.index(r - 1)
    scalars = [a for a, d in enumerate(degrees) if d == 1]
    support = [((a, 1), (long_orbit, 1)) for a in scalars]
    column = column_function(q, degrees, support)
    for h in levels[r]:
        values = column(h)
        if any((v - 1) % (q + 1) for v in values):
            raise ArithmeticError(f"nonintegral support coefficient q={q}, r={r}, h={h}")
        N = codimension_one_coefficient(q, degrees, h)
        if sum(values) != (q + 1) * (1 - N):
            raise ArithmeticError(f"top weight formula failed q={q}, r={r}, h={h}")


def check_lifted_identity(q, r, degrees, levels):
    sources = levels[r]
    rho = (degrees.index(r - 2), 1)
    column = column_function(q, degrees, sources)

    @cache
    def shifted(t):
        # Replace each low-rank Weil column by c_(rho+t) - c_t on G_r.
        # Evaluate both full columns before inspecting any source support.
        return tuple(a - b for a, b in zip(column((rho,) + t), column(t)))

    unit = shifted(())
    amplitude = (-q)**(r - 2) - 1
    positions = {}
    for k, source in enumerate(sources):
        if rho not in source:
            if unit[k]:
                raise ArithmeticError(f"off-support value at {source}")
            continue
        beta = tuple(part for part in source if part != rho)
        if beta in positions or unit[k] != amplitude:
            raise ArithmeticError(f"invalid long-orbit support at {source}")
        positions[beta] = k
    if positions.keys() != set(levels[2]):
        raise ArithmeticError("complement does not realize every weight-two type exactly once")

    scalars = [a for a, d in enumerate(degrees) if d == 1]
    singles = {a: shifted(((a, 1),)) for a in scalars}
    lhs = [(q*q - 1) * u - sum(vec[k] - u for vec in singles.values())
           for k, u in enumerate(unit)]
    rhs = [0] * len(sources)
    for beta in levels[2]:
        first, size = beta[0]
        if len(beta) == 2 and beta[1] == beta[0]:
            continue  # The identity runs over nonscalar types.
        full = shifted(beta)
        if degrees[first] == 2:
            # One simple block on a length-two orbit.
            values = (v - u for v, u in zip(full, unit))
            centralizer = q*q - 1
        elif size == 2:
            values = (v - u for v, u in zip(full, singles[first]))
            centralizer = q * (q + 1)
        else:
            second = beta[1][0]
            values = (v - a - b + u for v, a, b, u
                      in zip(full, singles[first], singles[second], unit))
            centralizer = (q + 1)**2
        matching = positions[beta]
        for k, value in enumerate(values):
            expected = amplitude * centralizer if k == matching else 0
            if value != expected:
                raise ArithmeticError(f"lifted injection failed q={q}, r={r}, {beta=}, {k=}")
            rhs[k] += value
    if lhs != rhs:
        raise ArithmeticError(f"lifted rank-two identity failed q={q}, r={r}")
    return len(positions)


def main():
    total = 0
    for q, r in ((2, 5), (3, 5), (4, 5), (5, 5), (2, 6), (3, 6)):
        degrees = orbit_degrees(q, r)
        levels = class_types(degrees, r)
        check_top_weights(q, r, degrees, levels)
        support_size = check_lifted_identity(q, r, degrees, levels)
        total += len(levels[r])
        print(f"q={q} r={r}: all {len(levels[r])} types, lifted support {support_size}")
    print(f"Checked top weights and lifted rank-two identities on {total} types.")


if __name__ == "__main__":
    main()
