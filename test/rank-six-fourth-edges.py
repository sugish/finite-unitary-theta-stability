"""Verify rank-six edge witnesses by exact Hall multiplication and the certified scalar cycle maps."""

import argparse
import json
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, product
from math import prod
from pathlib import Path
from runpy import run_path


root = Path(__file__).resolve().parents[1]
coprime = run_path(str(root / "tools" / "rank-six-fourth-coprime.py"))
fourth = coprime["fourth"]
source = fourth["third"]
arithmetic = source["arithmetic"]


@cache
def local_inverse(x, size):
    """The small change of basis from h-monomials to normalized Hall types."""
    shapes = [tuple(sorted(t)) for t in coprime["parts"](size)]
    rows = []
    for i, t in enumerate(shapes):
        values = coprime["class_h"](x, t)
        rows.append([Fraction(values.get(k, 0)) for k in shapes] +
                    [Fraction(i == j) for j in range(len(shapes))])
    for j in range(len(shapes)):
        i = next(i for i in range(j, len(shapes)) if rows[i][j])
        rows[i], rows[j] = rows[j], rows[i]
        pivot = rows[j][j]
        rows[j] = [a / pivot for a in rows[j]]
        for i, row in enumerate(rows):
            if i != j and row[j]:
                c = row[j]
                rows[i] = [a-c*b for a,b in zip(row, rows[j])]
    return shapes, [row[len(shapes):] for row in rows]


@cache
def local_product(x, a, b):
    if not a or not b:
        return {a or b: 1}
    shapes, inverse = local_inverse(x, sum(a)+sum(b))
    values = Counter()
    for s,c in coprime["class_h"](x, a).items():
        for t,v in coprime["class_h"](x, b).items():
            values[tuple(sorted(s+t))] += c*v
    out = Counter()
    for shape, row in zip(shapes, inverse):
        if values[shape]:
            for t, v in zip(shapes, row):
                out[t] += values[shape]*v
    return {t:v for t,v in out.items() if v}


def hall_product(q, degrees, a, b):
    choices = []
    for i in sorted({label for label,k in a+b}):
        left = tuple(k for j,k in a if i == j)
        right = tuple(k for j,k in b if i == j)
        local = local_product((-q)**degrees[i], left, right)
        choices.append([(tuple((i,k) for k in t), v) for t,v in local.items()])
    return {sum((t for t,v in choice), ()): prod(v for t,v in choice) for choice in product(*choices)}


def edge(q, degrees, levels, positions, i, j):
    x = -q
    kernels = [
        (1, ((i,1),(i,1),(j,2))),
        (-(1+x), ((i,2),(j,2))),
        (-1, ((i,1),(i,3))),
        (1+x, ((i,4),)),
    ]
    inputs = {(): q*q-1, **{t:-1 for t in levels[1]}}
    inputs.update({t:-1 for t in levels[2] if len(t)==1 or t[0] != t[1]})
    raw = Counter()
    for c, k in kernels:
        for t, a in inputs.items():
            for u,z in hall_product(q, degrees, tuple(sorted(k)), t).items():
                raw[u] += c*a*z
    image = Counter()
    marks = [(j,t) for j in (1,2,3) for t in levels[j]]
    for t, value in raw.items():
        if value:
            if Fraction(q**3*value).denominator != 1:
                raise ArithmeticError("uncleared transfer denominator")
            row = fourth["paired_row"](sum(degrees[s]*k for s,k in t), 6,
                                       source["subgroup_counts"](t, degrees, q), marks)
            for key,z in zip(positions,row):
                if z:
                    image[key] += value*z
    if any(Fraction(z).denominator != 1 for z in image.values()):
        raise ArithmeticError("nonintegral unscaled marked witness")
    image = {key:int(z) for key,z in image.items() if z}
    for a,b in permutations_of_two(levels[1]):
        alpha, beta = a[0][0], b[0][0]
        double = tuple(sorted(((alpha,1),(alpha,1),(beta,1))))
        expected = -int((alpha,beta)==(i,j)) - int(alpha==j)
        if (image.get(("t",double),0)-expected) % q:
            raise ArithmeticError("incorrect double-mark coefficient")
    return raw, image


def permutations_of_two(items):
    return ((a,b) for a in items for b in items if a != b)


def check(q):
    degrees = arithmetic["orbit_degrees"](q, 6)
    levels = arithmetic["class_types"](degrees, 6)
    positions = [("x",()),("u",())]
    for a in levels[1]:
        positions.extend([("y",a),("v",a)])
    positions.extend((letter,t) for letter,layer in (("z",levels[2]),("t",levels[3])) for t in layer)
    scalars = [t[0][0] for t in levels[1]]
    base = scalars[-1]
    pairs = list(combinations(scalars[:-1],2))
    marked = []
    for i,j in pairs:
        raw, image = edge(q, degrees, levels, positions, i,j)
        if (i,j) == pairs[0]:
            signed = {t: q**3*z*(-1)**sum(degrees[a]*k for a,k in t)*arithmetic["centralizer"](q,degrees,t)
                      for t,z in raw.items() if z}
            for t in levels[6]:
                if sum(signed.get(s,0)*n for s,n in source["subgroup_counts"](t,degrees,q).items()):
                    raise ArithmeticError(("the transferred source relation is not zero", t))
        marked.append(image)
    certificate = json.loads((root / "test" / "rank-six-fourth-q3.json").read_text())
    p = next(arithmetic["prime_divisors"](q))
    special = next((c for c in certificate["certificates"] if p in c["primes"]), {})
    table = certificate["marks"] | special.get("additional_marks", {})

    def score(key, a, b):
        letter,t = key
        one = tuple(sorted((k for i,k in t if i == a), reverse=True))
        two = tuple(sorted((k for i,k in t if i == b), reverse=True))
        if one == two:
            return 0
        orientation = 1 if one > two else -1
        first, second = sorted((one,two), reverse=True)
        name = lambda parts: "".join(map(str,parts)) or "-"
        other = sorted((degrees[i], tuple(sorted((k for j,k in t if j == i), reverse=True)))
                       for i in {j for j,k in t if j not in (a,b)})
        text = "/".join([name(first), name(second), *(f"{d}:{name(t)}" for d,t in other)])
        poly = table.get(letter+":"+text, [])
        return orientation*(poly[0] if poly else 0)

    for idx, (k,l) in enumerate(pairs):
        for jdx, image in enumerate(marked):
            entry = sum(z*(score(key,k,l)+score(key,l,base)+score(key,base,k)) for key,z in image.items())
            if (entry-int(idx==jdx)) % q:
                raise ArithmeticError(("wrong cycle pairing", idx, jdx, entry))
    print(f"q={q}: exact integral rank-six relation on {len(levels[6])} sources, "
          f"{len(pairs)} q-cubed edges, identity matrix against scalar cycle tests modulo q")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("q", type=int, nargs="+", choices=(2, 3, 4, 5, 7, 8, 9))
    for field in parser.parse_args().q:
        check(field)
