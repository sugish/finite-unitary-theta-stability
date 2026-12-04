"""Check rank-six scalar and mixed quadratic reductions by exact Hall multiplication."""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from runpy import run_path
import argparse


edge = run_path(str(Path(__file__).with_name("rank-six-fourth-edges.py")))
hall = edge["source"]
arithmetic = edge["arithmetic"]


def regular_multiset(labels, base):
    counts = Counter(labels)
    out = []
    for n in range(len(counts)+1):
        for removed in combinations(counts,n):
            remaining = [(i,k-int(i in removed)) for i,k in counts.items() if k>int(i in removed)]
            out.append(((-1)**n,tuple(sorted(remaining+[(base,n+1)]))))
    return out


def check(q):
    degrees = arithmetic["orbit_degrees"](q,6)
    levels = arithmetic["class_types"](degrees,3)
    M = q*q-1
    N = q*(q+1)
    labels = [i for i,d in enumerate(degrees) if d == 1]
    a,b,c,d = labels[:4]
    H = next(i for i,d in enumerate(degrees) if d == 2)

    def blocks(*parts):
        return tuple(sorted(parts))

    triples = blocks((a,1),(b,1),(c,1))
    plane = blocks((a,1),(b,1))
    quadratic = ((H,1),)
    repeated = [
        (regular_multiset((b,b,b),a), {((a,2),):-1},
         {((b,3),):1,blocks((a,2),(b,1)):-1}),
        (regular_multiset((a,b,c),d), {((d,2),):-1},
         {triples:1, **{blocks((d,2),(i,1)):-1 for i in (a,b,c)}, ((d,3),):2}),
        ([(1,blocks((a,1),(b,1),(c,2))),(-1,blocks((b,1),(c,3))),
          (-1,blocks((a,1),(c,3))),(1,((c,4),))],
         {plane:1}, {triples:1,((c,3),):-1}),
        ([(1,blocks((H,1),(a,2))),(-1,((a,4),))],
         {quadratic:1}, {blocks((H,1),(a,1)):1,((a,3),):-1}),
    ]
    sizes = {t:j for j,group in enumerate(levels) for t in group}
    inputs = {():M, **{t:-1 for t in levels[1]}}
    inputs.update({t:-1 for t in levels[2] if len(t)==1 or t[0]!=t[1]})
    positions = [("x",()),("u",())]
    for t in levels[1]:
        positions.extend([("y",t),("v",t)])
    positions.extend((name,t) for name,j in (("z",2),("t",3)) for t in levels[j])
    marks = [(j,t) for j in (1,2,3) for t in levels[j]]

    for kernels,C2,C3 in repeated:
        raw, translated = Counter(),Counter()
        for sign,k in kernels:
            for t,v in hall["subgroup_counts"](k,degrees,q).items():
                if t in sizes:
                    translated[t] += sign*v
            for t,z in inputs.items():
                for ambient,v in edge["hall_product"](q,degrees,k,t).items():
                    raw[ambient] += sign*z*v
        if any(translated[t] != C2.get(t,0)+C3.get(t,0) for t in sizes):
            raise ArithmeticError("unexpected translated mark through weight three")
        actual = Counter()
        for t,z in raw.items():
            if not z:
                continue
            if Fraction(q*q*z).denominator!=1:
                raise ArithmeticError("regular transfer denominator exceeds q^2")
            j = sum(degrees[i]*k for i,k in t)
            row = edge["fourth"]["paired_row"](j,6,hall["subgroup_counts"](t,degrees,q),marks)
            for pos,v in zip(positions,row):
                if v:
                    actual[pos] += z*v
        expected = Counter({("z",t):(M+N)*v for t,v in C2.items()})
        expected.update({("t",t):M*v for t,v in C3.items()})
        for t,z in C2.items():
            for line in levels[1]:
                for ambient,v in edge["hall_product"](q,degrees,line,t).items():
                    expected["t",ambient] += q*z*v
        if actual != expected:
            raise ArithmeticError("marked relation differs from the predicted formula")

    # Check the overlap formula in the rank-two regular plane kernel.
    for line,other in ((a,b),(b,a)):
        got = {t:q*v for t,v in edge["hall_product"](q,degrees,((line,1),),plane).items()}
        want = {blocks((line,2),(other,1)):1+q, blocks((line,1),(line,1),(other,1)):-1}
        if got != want:
            raise ArithmeticError("incorrect mixed-plane overlap")
    print(f"q={q}: all four kernels, all marked coefficients and both directed overlaps agree")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("q",type=int,nargs="+",choices=(3,4,5,7,8,9))
    for q in parser.parse_args().q:
        check(q)
