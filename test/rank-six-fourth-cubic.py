"""Check the rank-six lift of the small mean and the individual cubic-mark detector."""

import argparse
from collections import Counter
from itertools import combinations, permutations
from math import prod
from pathlib import Path
from runpy import run_path


source = run_path(str(Path(__file__).resolve().parents[1] / "tools" / "third-boundary.py"))
arithmetic = source["arithmetic"]


def small_mean(q, degrees):
    """Integer numerators for the rank-six evaluations, with common denominator X^3."""
    x = -q
    out = Counter()

    def add(n, *blocks):
        shape = tuple(sorted(blocks))
        if sum(degrees[i] * k for i, k in shape) != 6:
            raise ArithmeticError("evaluation outside rank six")
        out[shape] += n

    scalars = [a for a, d in enumerate(degrees) if d == 1]
    quadratic = [a for a, d in enumerate(degrees) if d == 2]
    cubic = [a for a, d in enumerate(degrees) if d == 3]
    for a in scalars:
        add(x - x**3, (a, 6))  # single scalar terms in M3 and -M1
        add(-(1 + x), (a, 4), (a, 2))
        add(1, (a, 4), (a, 1), (a, 1))
        for h in quadratic:
            add(-x**3, (a, 4), (h, 1))
    for a, b in permutations(scalars, 2):
        add(-x**2, (a, 5), (b, 1))
        add(x**2, (a, 4), (a, 1), (b, 1))
    for a, b, c in combinations(scalars, 3):
        add(x**3, (a, 4), (b, 1), (c, 1))
    for h in cubic:
        add(x**3, (h, 2))
    return out


def transfer_relation(q, degrees, layers, degree, cubic):
    """Transfer the rank-two identity and multiply it by a cubic difference."""
    kernel = 0
    coefficients = Counter()
    nonscalar = [t for t in layers[2] if len(t) == 1 or t[0] != t[1]]
    for t, a in [((), q*q-1), *((t, -1) for t in layers[1] + nonscalar)]:
        overlap = [(i,k) for i,k in t if i == kernel]
        split = tuple(sorted((*t, (kernel, 1))))
        if overlap:
            rest = list(t)
            rest.remove(overlap[0])
            joined = tuple(sorted((*rest, (kernel, overlap[0][1]+1))))
            coefficients[joined] += a*(q+1)
            coefficients[split] -= a
        else:
            coefficients[split] += q*a
    difference = sum((int(degree[t] == 2)-int(degree[t] == 3)) * n for t,n in coefficients.items())
    if difference != q*(q*q-1):
        raise ArithmeticError("wrong cubic difference coefficient")
    scaled = {t: a * (-1)**degree[t] * arithmetic["centralizer"](q, degrees, t)
              for t,a in coefficients.items()}
    for s in layers[6]:
        if any(i in (cubic, cubic+1) for i, _ in s):
            counts = source["subgroup_counts"](s, degrees, q)
            if sum(z * scaled.get(t, 0) for t, z in counts.items()):
                raise ArithmeticError(("nonzero transferred cubic relation", s))


def check(q):
    x = -q
    degrees = arithmetic["orbit_degrees"](q, 8)
    layers = arithmetic["class_types"](degrees, 8)
    degree = {t: j for j, layer in enumerate(layers) for t in layer}
    cubic = degrees.index(3)
    atom = ((cubic, 1),)
    if degrees[cubic+1] != 3:
        raise ArithmeticError("two cubic orbits required")
    transfer_relation(q, degrees, layers, degree, cubic)
    evaluators = small_mean(q, degrees)
    evaluate = arithmetic["column_function"](q, degrees, list(evaluators))
    line_counts = {s: sum(n for t, n in source["subgroup_counts"](s, degrees, q).items() if degree[t] == 1)
                   for s in layers[2]}
    prime = next(arithmetic["prime_divisors"](q))
    for h in layers[3]:
        counts = source["subgroup_counts"](h, degrees, q)
        n1 = sum(n for t, n in counts.items() if degree[t] == 1)
        flags = sum(n * line_counts[t] for t, n in counts.items() if degree[t] == 2)
        f = 1 - 2 * n1 + flags
        blocks = Counter(i for i, _ in h)
        mobius = prod((-1)**k * (x**degrees[i])**(k * (k-1) // 2) for i, k in blocks.items())
        if any(k > 1 for _, k in h):
            mobius = 0
        c = arithmetic["centralizer"](q, degrees, h)
        if f != -mobius or f % source["primary_part"](c, prime) or (h == atom and f != 1):
            raise ArithmeticError(("incorrect Mobius witness", h))

    for j, layer in enumerate(layers):
        for h in layer:
            value, remainder = divmod(sum(a*b for a, b in zip(evaluators.values(), evaluate(h))), x**3)
            counts = source["subgroup_counts"](h, degrees, q)
            psi = sum(n * (int(degree[t] == 2) - int(degree[t] == 3)) for t, n in counts.items())
            if remainder or (value - psi) % q:
                raise ArithmeticError(("incorrect lifted mean", h))

            # Count P inside the intermediate submodule of size five or six.
            # On weight eight the complements in h/P have sizes two and three.
            if j == 8:
                flag_value = 0
                for t, n in counts.items():
                    if degree[t] in (5, 6):
                        nblocks = sum(i == cubic for i, _ in t)
                        b = (x**(3*nblocks)-1) // (x**3-1)
                        flag_value += (1 if degree[t] == 5 else -1) * n * b
                if flag_value:
                    raise ArithmeticError(("nonzero boundary flag difference", h))
    print(f"q={q}: lifted mean on {sum(map(len, layers))} target types through rank eight; "
          f"{len(layers[8])} boundary checks and {len(layers[3])} Mobius checks passed", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("q", nargs="+", type=int, choices=(2, 3, 4, 5))
    for field in parser.parse_args().q:
        check(field)
