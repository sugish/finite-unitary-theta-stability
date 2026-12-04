"""Verify three single-scalar maps to Z/q^3 on the rank-seven fourth boundary."""

import argparse
from collections import Counter
from functools import cache
import gzip
import json
from math import gcd
from pathlib import Path
from runpy import run_path


here = Path(__file__).resolve().parent
hall = run_path(str(here / "rank-seven-fourth-profile.py"))
add,multiply,term,coefficient = (hall[k] for k in ("add","multiply","term","coefficient"))
key,profiles,central,count = (hall[k] for k in ("key","profiles","centralizer","count"))
scale = hall["SCALE"]
pairs = {"x":(3,7),"u":(4,6),"y":(4,7),"v":(5,6),"z":(5,7),"t":(6,7)}
weights = {"x":0,"u":0,"y":1,"v":1,"z":2,"t":3}
tops = profiles(7)
lower = [(j,t) for j in range(7) for t in profiles(j)]
marks = {name+":"+key(t):(name,t) for name,d in weights.items() for t in profiles(d)}


@cache
def ambient(j, smaller):
    """Y^21*7! times the signed contributions of top types to this lower injection."""
    w,unit = central(smaller)
    terms = []
    for i,large in enumerate(tops):
        b = count(large,smaller,True)
        if b:
            v,den = central(large)
            poly = multiply(multiply(unit,hall["inverse"](den)),b)
            terms.append((i,multiply(term(21+w-v,(-1)**(j+7)),poly)))
    return terms


def check_row(which, cert, prime):
    polynomials, residues = cert["marks"], cert["residue"]
    den = cert["denominator"]
    if den <= 0 or (prime and den%prime == 0):
        raise ArithmeticError("nonunit detector denominator")
    if not prime:
        rest = den
        while gcd(rest,scale)>1:
            rest //= gcd(rest,scale)
        if rest!=1:
            raise ArithmeticError("uncovered generic prime")
    if set(polynomials)-set(marks) or set(residues)-{key(t) for t in tops}:
        raise ArithmeticError("unknown orbit profile")

    def marked(j,t):
        out = ()
        for name,poly in polynomials.items():
            kind,typ = marks[name]
            lo,hi = pairs[kind]
            if j in (lo,hi):
                out = add(out,multiply(poly,count(t,typ,False)),1 if j==lo else -1)
        return out

    def leading(name):
        return coefficient(polynomials.get(name,()),0)

    probes = [leading("y:1")-leading("y:-/1:1"),leading("v:1")-leading("v:-/1:1"),
              leading("t:-/3:1")]
    if probes != [den*int(which==i) for i in range(3)]:
        raise ArithmeticError(("leading probe matrix",which,probes))
    if which == 0:
        for plane,triple in (("2","3"),("11","21")):
            tags = ("x:-","y:-/1:1",f"z:-/1:{plane}",f"t:-/1:{triple}")
            if sum(leading(k) for k in tags) != -den:
                raise ArithmeticError(("unmarked-scalar Jordan witness",plane,triple))
    top = [add(marked(7,t),multiply(term(3),residues.get(key(t),()))) for t in tops]
    guard = {2:4,3:2,5:1,7:1}.get(prime,0)
    for j,t in lower:
        value = multiply(term(21,-scale),marked(j,t))
        for i,poly in ambient(j,t):
            value = add(value,multiply(poly,top[i]))
        if any(value[:24]):
            raise ArithmeticError(("nonzero low coefficient",prime,which,key(t)))
        for h in range(guard):
            if coefficient(value,24+h) % prime**(guard-h):
                raise ArithmeticError(("nonintegral specialized congruence",prime,which,key(t),h))


def run(only=None):
    with gzip.open(here / "rank-seven-fourth-standard.json.gz","rt",encoding="ascii") as stream:
        data = json.load(stream)
    if set(data)!={"generic","2","3"}:
        raise ArithmeticError("expected the generic and two small-characteristic tables")
    for case in ("generic","2","3","5","7"):
        if only and case!=only:
            continue
        certificates = data[case] if case in data else data["generic"]
        if set(certificates)!={"0","1","2"}:
            raise ArithmeticError("three detector rows are required")
        for which,cert in certificates.items():
            check_row(int(which),cert,0 if case=="generic" else int(case))
        print(f"{case}: three genuine maps, {len(tops)} top and {len(lower)} lower profiles",flush=True)


def direct(q):
    """Replay the single-scalar and alternating relations on all labelled rank-seven types."""
    source = run_path(str(here.parent / "tools" / "third-boundary.py"))
    if not source["prime_power"](q):
        raise ValueError("q must be a prime power")
    arithmetic = source["arithmetic"]
    degrees = arithmetic["orbit_degrees"](q,7)
    levels = arithmetic["class_types"](degrees,7)
    sizes = {t:j for j,types in enumerate(levels) for t in types}
    p = next(arithmetic["prime_divisors"](q))
    modulus = q**24
    case = str(p) if p in (2,3) else "generic"
    with gzip.open(here / "rank-seven-fourth-standard.json.gz","rt",encoding="ascii") as stream:
        certificates = json.load(stream)[case]
    triangle = json.loads((here / "rank-seven-fourth-triangle.json").read_text(encoding="ascii"))[case]

    @cache
    def label(t,ntags):
        groups = {}
        for i,k in t:
            groups.setdefault(i,[]).append(k)
        pinned = [tuple(reversed(groups.pop(i,[]))) for i in range(ntags)]
        rest = tuple(sorted((degrees[i],tuple(reversed(v))) for i,v in groups.items()))
        if len(set(pinned))!=ntags:
            return 0,""
        inversions = sum(s<t for i,s in enumerate(pinned) for t in pinned[i+1:])
        return (-1)**inversions,key((tuple(sorted(pinned,reverse=True)),rest))

    def evaluate(polys):
        return {s:sum(c*q**i for i,c in enumerate(poly))%modulus for s,poly in polys.items()}

    rows = [(1,evaluate(cert["marks"]),evaluate(cert["residue"]),Counter()) for cert in certificates.values()]
    rows.append((3,{"t:11/1/-":triangle["denominator"]},evaluate(triangle["residual"]),Counter()))

    def projected(j,subgroups,table,ntags):
        total=0
        for kind,(lo,hi) in pairs.items():
            if j in (lo,hi):
                sign = 1 if j==lo else -1
                for t,val in subgroups.items():
                    if sizes[t]==weights[kind]:
                        orientation,tag = label(t,ntags)
                        total += sign*orientation*val*table.get(kind+":"+tag,0)
        return total

    for t in levels[7]:
        c = arithmetic["centralizer"](q,degrees,t)
        part = source["primary_part"](c,p)
        reciprocal = -(q**21//part)*pow(c//part,-1,modulus)
        subs = source["subgroup_counts"](t,degrees,q)
        for ntags,table,residues,acc in rows:
            orientation,top_label = label(t,ntags)
            corrected = projected(7,subs,table,ntags)+q**3*orientation*residues.get(top_label,0)
            weight = reciprocal*corrected%modulus
            for s,n in subs.items():
                if s!=t:
                    acc[s] += weight*n
    for j,types in enumerate(levels[:7]):
        for t in types:
            c = (-1)**j*arithmetic["centralizer"](q,degrees,t)
            subs = source["subgroup_counts"](t,degrees,q)
            for ntags,table,_,acc in rows:
                if (acc[t]*c-q**21*projected(j,subs,table,ntags))%modulus:
                    raise ArithmeticError(("labelled lower injection",q,ntags,t))
    print(f"q={q}: three single-scalar maps and one alternating map on all {len(levels[7])} "
          f"labelled sources and {sum(map(len,levels[:7]))} lower injections")


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case",choices=("generic","2","3","5","7"))
    parser.add_argument("--direct",nargs="*",type=int,default=[])
    args = parser.parse_args()
    run(args.case)
    for q in args.direct:
        direct(q)
