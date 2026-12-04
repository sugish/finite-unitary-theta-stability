"""Check square-order scalar flag witnesses from regular four-dimensional kernels."""

import argparse
from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path
from runpy import run_path


edge = run_path(str(Path(__file__).with_name("rank-six-fourth-edges.py")))
hall = edge["source"]
arithmetic = hall["arithmetic"]


def rank(rows, p):
    pivots = {}
    for v in rows:
        for j in sorted(pivots):
            if v[j] % p:
                v = [(a-v[j]*b) % p for a,b in zip(v,pivots[j])]
        i = next((j for j,a in enumerate(v) if a % p), None)
        if i is not None:
            inv = pow(v[i], -1, p)
            pivots[i] = [a*inv % p for a in v]
    return len(pivots)


def check(q):
    d = arithmetic["orbit_degrees"](q,6)
    lv = arithmetic["class_types"](d,6)
    p = next(arithmetic["prime_divisors"](q))
    scalars = [t[0][0] for t in lv[1]]
    base = scalars[-1]
    tests = list(combinations_with_replacement(scalars[:-1],3))
    inputs = {():q*q-1, **{t:-1 for t in lv[1]}}
    inputs.update({t:-1 for t in lv[2] if len(t)==1 or t[0]!=t[1]})
    marks = [(j,t) for j in (1,2,3) for t in lv[j]]
    cube_start = 2 + 2*len(scalars) + len(lv[2])

    def predicted(s,t):
        return int(s==t) + 1 - sum(1+s.count(i) for i in set(t))

    for t in [(0,0,0),(0,0,1),(0,1,2)]:
        sizes = Counter(t)
        raw = Counter()
        for l in range(len(sizes)+1):
            for removed in combinations(sizes,l):
                kernel = [(i,k-int(i in removed)) for i,k in sizes.items() if k>int(i in removed)]
                kernel.append((base,l+1))
                for s, a in inputs.items():
                    for u, n in edge["hall_product"](q, d, tuple(sorted(kernel)), s).items():
                        raw[u] += (-1)**l*a*n
        # Rebuild every coefficient in the formal marked row from the
        # ascending Hall transfers, without using the closed expression.
        width = cube_start + len(lv[3])
        image = [0]*width
        for u, v in raw.items():
            if Fraction(q*q*v).denominator != 1:
                raise ArithmeticError("uncleared q^2 source denominator")
            j = sum(d[i]*k for i,k in u)
            row = edge["fourth"]["paired_row"](j,6,hall["subgroup_counts"](u,d,q),marks)
            image = [x+v*y for x,y in zip(image,row)]
        if any(Fraction(a).denominator != 1 for a in image):
            raise ArithmeticError("nonintegral marked witness")
        # Modulo q, all compatible scalar composition flags have count one.
        by_multiset = Counter()
        for u,z in zip(lv[3],image[cube_start:]):
            if all(d[i] == 1 for i,k in u):
                labels = tuple(sorted(i for i,k in u for _ in range(k)))
                by_multiset[labels] += int(z)
        for s in tests:
            result = 0
            for switches in product((0,1),repeat=3):
                seq = tuple(sorted(base if b else i for b,i in zip(switches,s)))
                result += (-1)**sum(switches)*by_multiset[seq]
            if (result-(q*q-1)*predicted(s,t)) % q:
                raise ArithmeticError(("incorrect scalar flag incidence", s, t))

    observed = rank(([predicted(s,t) % p for t in tests] for s in tests), p)
    if observed != len(tests):
        raise ArithmeticError("scalar flag matrix singular")
    print(f"q={q}: three scalar multiplicity patterns verified by Hall multiplication; "
          f"rank {observed} of {len(tests)} modulo {p}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("q",type=int,nargs="+",choices=(3,4,5,7,8,9))
    for field in parser.parse_args().q:
        check(field)
