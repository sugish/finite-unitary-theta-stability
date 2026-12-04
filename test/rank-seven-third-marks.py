"""Construct and verify two-orbit mark certificates through a specified source rank."""

import argparse
from collections import defaultdict
from functools import cache
from pathlib import Path
from runpy import run_path


here = Path(__file__).resolve().parent
injections = run_path(str(here / "rank-three-transfer.py"))["local_injections"]
subgroup = run_path(str(here / "rank-five-third-local-mark.py"))["subgroup"]
BASE = 1_000_003  # Used only to find small candidate coefficients.


@cache
def partitions(n, limit=None):
    if not n:
        return ((),)
    largest = n if limit is None else min(n, limit)
    return tuple((i,) + rest for i in range(1, largest+1)
                 for rest in partitions(n-i, i))


def profiles(n, d):
    return [(a, b) for j in range(n//d+1)
            for a in partitions(n-j*d) for b in partitions(j)]


def mark_terms(kind):
    """Orbit factors and coefficient (constant, linear in X) of each mark."""
    line, jordan, plane = (1,), (2,), (1, 1)
    if kind == "quadratic":
        return [((), line, (1, 0)), (jordan, (), (-1, 0)), (plane, (), (-1, 1))]
    if kind == "mixed":
        return [(line, line, (1, 0)), (jordan, (), (-1, 0)),
                (plane, (), (-1, 0)), ((), plane, (0, -1))]
    return [(jordan, (), (1, 0)), ((), jordan, (-1, 0)),
            (plane, (), (1, -1)), ((), plane, (-1, 1))]


def mass_factors(d):
    """(1-u^2) H_1 H_d modulo X^2, factors 1-(c+eX)u^j."""
    scalar = [(1, 1, 0), (1, 0, 1)]
    return [(2, 1, 0)] + scalar + (scalar if d == 1 else [(2, 1, 0)])


def sorted_parts(t):
    return tuple(sorted(t))


@cache
def numeric_injection(s, t, d):
    return injections(sorted_parts(s), sorted_parts(t), BASE**d)


@cache
def numeric_subgroup(s, t, d):
    return numeric_injection(s, t, d)//numeric_injection(s, s, d)


def numeric_inputs(k, d, kind):
    sources = profiles(k, d)
    L = [1] + [0]*k
    for j, c, e in mass_factors(d):
        for i in range(k, j-1, -1):
            L[i] -= (c+e*BASE)*L[i-j]
    matrix, rhs = [], []
    for j in range(k+1):
        for a, b in profiles(j, d):
            matrix.append([numeric_injection(a, s, 1)*numeric_injection(b, t, d)
                           for s, t in sources])
            mark = sum((c+e*BASE)*numeric_subgroup(s, a, 1)*numeric_subgroup(t, b, d)
                       for s, t, (c, e) in mark_terms(kind))
            rhs.append(mark*L[k-j])
    return sources, matrix, rhs


def candidates(k, d, kind):
    """Seek X^D w_s modulo X^(D+2) by substituting a large integer for X."""
    sources, matrix, rhs = numeric_inputs(k, d, kind)
    depth = k*(k-1)//2
    powers = [BASE**i for i in range(depth+3)]
    modulus = powers[-1]
    matrix = [[v % modulus for v in row] for row in matrix]
    rhs = [v*powers[depth] % modulus for v in rhs]
    width = len(sources)
    pivots = []
    for j in range(width):
        lowest = depth+2
        for i in range(j, len(matrix)):
            for h in range(j, width):
                entry = matrix[i][h]
                if entry % powers[lowest]:
                    index = 0
                    while entry % powers[index+1] == 0:
                        index += 1
                    lowest, pos, col = index, i, h
                if lowest == 0:
                    break
            if lowest == 0:
                break
        if lowest == depth+2:
            break
        matrix[j], matrix[pos] = matrix[pos], matrix[j]
        rhs[j], rhs[pos] = rhs[pos], rhs[j]
        for row in matrix:
            row[j], row[col] = row[col], row[j]
        sources[j], sources[col] = sources[col], sources[j]
        divisor = powers[lowest]
        unit = pow(matrix[j][j]//divisor, -1, modulus)
        matrix[j] = [v*unit % modulus for v in matrix[j]]
        rhs[j] = rhs[j]*unit % modulus
        if rhs[j] % divisor:
            raise ArithmeticError("inconsistent candidate pivot")
        pivots.append(divisor)
        for i in range(j+1, len(matrix)):
            scale = matrix[i][j]//divisor
            if scale:
                matrix[i][j] = 0
                rhs[i] = (rhs[i]-scale*rhs[j]) % modulus
                for h in range(j+1, width):
                    matrix[i][h] = (matrix[i][h]-scale*matrix[j][h]) % modulus
    if any(rhs[len(pivots):]):
        raise ArithmeticError("inconsistent candidate system")
    solution = [0]*width
    for j in reversed(range(len(pivots))):
        total = rhs[j] - sum(matrix[j][h]*solution[h] for h in range(j+1, width))
        solution[j] = (total % modulus)//pivots[j]
    result = {}
    for s, value in zip(sources, solution):
        coefficients = {}
        for e in range(-depth, 2):
            digit = (value+BASE//2) % BASE-BASE//2
            if digit:
                coefficients[e] = digit
            value = (value-digit)//BASE
        if coefficients:
            result[s] = coefficients
    return result


def mul_linear(v, w):
    return (v[0]*w[0], v[1]*w[0]+v[0]*w[1])


@cache
def injection_polynomial(domain, ambient, d):
    """Full integer coefficients from independent socle vectors in the ambient type."""
    result = {0: 1}
    for used, length in enumerate(sorted(domain, reverse=True)):
        dim = sum(i >= length for i in ambient)
        if dim <= used:
            return {}
        lift = sum(min(length-1, i) for i in ambient)
        updated = defaultdict(int)
        for n, a in result.items():
            updated[n+d*(lift+dim)] += a
            updated[n+d*(lift+used)] -= a
        result = {i: a for i, a in updated.items() if a}
    return result


def verify(k, d, kind, weights):
    # Exact polynomial verification. BASE does not occur in this function.
    L = [(1, 0)] + [(0, 0)]*k
    for j, c, e in mass_factors(d):
        for i in range(k, j-1, -1):
            x, y = mul_linear(L[i-j], (c, e))
            L[i] = (L[i][0]-x, L[i][1]-y)
    tested = 0
    for j in range(k+1):
        for a, b in profiles(j, d):
            mark = [0, 0]
            for s, t, coefficient in mark_terms(kind):
                count = mul_linear(subgroup(a, s, 1), subgroup(b, t, d))
                v, w = mul_linear(coefficient, count)
                mark[0] += v
                mark[1] += w
            desired = mul_linear(mark, L[k-j])
            diff = defaultdict(int, {0: -desired[0], 1: -desired[1]})
            for (s, t), poly in weights.items():
                ia, ib = injection_polynomial(a, s, 1), injection_polynomial(b, t, d)
                for n, value in poly.items():
                    for e, c in ia.items():
                        for f, h in ib.items():
                            if n+e+f < 2:
                                diff[n+e+f] += value*c*h
            if any(diff.values()):
                raise ArithmeticError((kind, k, a, b, dict(diff)))
            tested += 1
    return tested


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rank", type=int, default=7, help="highest local source weight (default 7)")
    rank = parser.parse_args().rank
    if rank < 0:
        parser.error("rank must be nonnegative")
    for kind in ("jordan", "mixed", "quadratic"):
        d = 2 if kind == "quadratic" else 1
        count = size = maximum = 0
        for k in range(rank+1):
            weights = candidates(k, d, kind)
            count += verify(k, d, kind, weights)
            coeffs = [v for w in weights.values() for v in w.values()]
            size += len(coeffs)
            maximum = max([maximum] + [abs(v) for v in coeffs])
        print(f"{kind}: {count} exact Laurent identities, {size} nonzero coefficients, "
              f"largest absolute coefficient {maximum}")
