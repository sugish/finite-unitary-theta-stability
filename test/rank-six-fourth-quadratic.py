"""Check the integral relation and the dual matrix for mixed quadratic and scalar marks."""

import argparse
from collections import Counter
from math import gcd
from pathlib import Path
from runpy import run_path


fourth = run_path(str(Path(__file__).resolve().parents[1] / "tools" / "fourth-boundary.py"))
source = fourth["third"]
arithmetic = source["arithmetic"]


def join(t, blocks):
    return tuple(sorted((*t, *blocks)))


def relation(q, levels, kernel, quadratic):
    """q^2 T_kernel(rank-two identity), followed by T_quadratic."""
    x = -q
    inputs = {(): q*q-1, **{t: -1 for t in levels[1]}}
    inputs.update({t: -1 for t in levels[2] if len(t) == 1 or t[0] != t[1]})
    first = Counter()
    for t, a in inputs.items():
        if len(kernel) == 1:
            i = kernel[0]
            local = [k for label, k in t if label == i]
            rest = tuple((label, k) for label, k in t if label != i)
            if not local:
                terms = [((2,), q*q)]
            elif local == [1]:
                terms = [((3,), x*(x-1)), ((2,1), x)]
            elif local == [2]:
                terms = [((4,), x*(x-1)), ((3,1), x-1), ((2,2), 1)]
            else:
                raise ArithmeticError(("unexpected rank-two input", t))
            for parts, z in terms:
                first[join(rest, [(i, k) for k in parts])] += a*z
        else:
            # Distinct scalar kernels factor locally. Clear one X at each.
            pieces = {t: a}
            for i in kernel:
                updated = Counter()
                for u, z in pieces.items():
                    local = [k for label, k in u if label == i]
                    if local:
                        rest = tuple((label,k) for label,k in u if label != i)
                        updated[join(rest, [(i,local[0]+1)])] += (x-1)*z
                        updated[join(u, [(i,1)])] += z
                    else:
                        updated[join(u, [(i,1)])] += x*z
                pieces = updated
            first.update(pieces)

    second = Counter()
    for t, a in first.items():
        local = [k for i, k in t if i == quadratic]
        if not local:
            second[join(t, [(quadratic, 1)])] += a
            continue
        if local != [1] or a % (q*q):
            raise ArithmeticError(("uncleared quadratic denominator", t, a))
        rest = tuple((i,k) for i,k in t if i != quadratic)
        second[join(rest, [(quadratic,2)])] += (a // (q*q)) * (q*q-1)
        second[join(t, [(quadratic,1)])] += a // (q*q)
    return second


def check(q):
    degrees = arithmetic["orbit_degrees"](q, 6)
    levels = arithmetic["class_types"](degrees, 6)
    degree = {t: j for j, layer in enumerate(levels) for t in layer}
    scalars = [i for i,d in enumerate(degrees) if d == 1]
    quadratics = [i for i,d in enumerate(degrees) if d == 2]
    a,b = scalars[:2]
    h,r = quadratics[:2]
    D = q*q*(q*q-1)
    marks = [(j,t) for j in (1,2,3) for t in levels[j]]
    width = 2 + len(levels[1]) + len(marks)
    relations = []
    for kernel in ((a,), (a,b)):
        total = Counter()
        predicted = Counter()
        for k, sign in ((h,1), (r,-1)):
            predicted[((k,1),)] = sign*q*q*(2*q*q+q-1)
            for i in scalars:
                predicted[join((), [(k,1),(i,1)])] = sign*(q**3 + D*int(i in kernel))
            for t, z in relation(q, levels, kernel, k).items():
                total[t] += sign*z
        image = [0]*width
        expected = [0]*(2+2*len(scalars)) + [predicted[t] for layer in levels[2:4] for t in layer]
        signed = {}
        for t,z in total.items():
            if z:
                j = degree[t]
                row = fourth["paired_row"](j, 6, source["subgroup_counts"](t, degrees, q), marks)
                image = [v+z*w for v,w in zip(image,row)]
                signed[t] = z*(-1)**j * arithmetic["centralizer"](q, degrees, t)
        if image != expected:
            raise ArithmeticError(("incorrect marked image", kernel))
        relations.append(signed)
    for t in levels[6]:
        counts = source["subgroup_counts"](t, degrees, q)
        if any(sum(value*signed.get(s,0) for s,value in counts.items()) for signed in relations):
            raise ArithmeticError(("rank-six relation failed", t))
    if gcd(q, len(scalars)*len(quadratics)) != 1:
        raise ArithmeticError("dual matrix fails to split over the defining prime")
    print(f"q={q}: both transfers vanish on all {len(levels[6])} rank-six sources, both full marked rows match; "
          f"{(q+1)*(len(quadratics)-1)} exact quadratic/scalar directions")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("q", nargs="+", type=int, choices=(3, 4, 5, 7, 8, 9))
    for field in parser.parse_args().q:
        check(field)
