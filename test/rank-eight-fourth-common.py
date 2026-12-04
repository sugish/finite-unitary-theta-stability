"""Verify the symmetric Z/q^4 character at the rank-eight fourth boundary."""

from functools import cache
import argparse
from collections import Counter
import gzip
import json
from math import gcd
from pathlib import Path
from runpy import run_path


here = Path(__file__).resolve().parent
hall = run_path(str(here/"rank-seven-fourth-profile.py"),init_globals={"RANK":8,"LIMIT":40})
add,multiply,term,coefficient = (hall[k] for k in ("add","multiply","term","coefficient"))
key,profiles,central,count = (hall[k] for k in ("key","profiles","centralizer","count"))
scale = hall["SCALE"]
pairs = {"x":(4,8),"u":(5,7),"y":(5,8),"v":(6,7),"z":(6,8),"t":(7,8)}
weights = {"x":0,"u":0,"y":1,"v":1,"z":2,"t":3}
tops = profiles(8,0)
lower = [(j,t) for j in range(8) for t in profiles(j,0)]
marks = {name+":"+key(t):(name,t) for name,d in weights.items() for t in profiles(d,0)}


@cache
def ambient(j, smaller):
    w,unit = central(smaller)
    terms = []
    for i,large in enumerate(tops):
        b = count(large,smaller,True)
        if b:
            v,den = central(large)
            poly = multiply(multiply(unit,hall["inverse"](den)),b)
            terms.append((i,multiply(term(28+w-v,(-1)**j),poly)))
    return terms


def check(cert,prime):
    polynomials, residues = cert["marks"], cert["residue"]
    den = cert["denominator"]
    if den<=0 or (prime and den%prime==0):
        raise ArithmeticError("nonunit detector denominator")
    if not prime:
        d=den
        while gcd(d,scale)>1:
            d//=gcd(d,scale)
        if d!=1:
            raise ArithmeticError("uncovered generic prime")
    if set(polynomials)-set(marks) or set(residues)-{key(t) for t in tops}:
        raise ArithmeticError("unknown orbit profile")
    if polynomials!={"x:":[1],"y:1:1":[-1],"v:1:1":[1]} or den!=1:
        raise ArithmeticError("unexpected weights in the common coordinate")

    def marked(j,t):
        total=()
        for name,poly in polynomials.items():
            kind,typ=marks[name]
            lo,hi=pairs[kind]
            if j in (lo,hi):
                total=add(total,multiply(poly,count(t,typ,False)),1 if j==lo else -1)
        return total

    upper=[add(marked(8,t),multiply(term(4),residues.get(key(t),()))) for t in tops]
    guard={2:7,3:2,5:1,7:1}.get(prime,0)
    for j,t in lower:
        value=multiply(term(28,-scale),marked(j,t))
        for i,poly in ambient(j,t):
            value=add(value,multiply(poly,upper[i]))
        if any(value[:32]):
            raise ArithmeticError(("nonzero low coefficient",prime,j,key(t)))
        for h in range(guard):
            if coefficient(value,32+h)%prime**(guard-h):
                raise ArithmeticError(("insufficient divisibility",prime,j,key(t),h))


def direct(q,cert):
    """Evaluate the rational functional on every individual lower injection."""
    source=run_path(str(here.parent/"tools"/"third-boundary.py"))
    if not source["prime_power"](q):
        raise ValueError("q must be a prime power")
    arithmetic=source["arithmetic"]
    degrees=arithmetic["orbit_degrees"](q,8)
    levels=arithmetic["class_types"](degrees,8)
    scalars={t for t in levels[1]}
    p=next(arithmetic["prime_divisors"](q))
    modulus=q**32
    corrections={tag:sum(z*q**i for i,z in enumerate(poly)) for tag,poly in cert["residue"].items()}
    samples=Counter()

    def label(t):
        groups={}
        for i,k in t:
            groups.setdefault(i,[]).append(k)
        return key(((),tuple(sorted((degrees[i],tuple(reversed(g))) for i,g in groups.items()))))

    def projection(j,subs):
        lines=sum(v for s,v in subs.items() if s in scalars)
        return ((j==4)-(j==8)) - ((j==5)-(j==8))*lines + ((j==6)-(j==7))*lines

    for t in levels[8]:
        c=arithmetic["centralizer"](q,degrees,t)
        part=source["primary_part"](c,p)
        reciprocal=(q**28//part)*pow(c//part,-1,modulus)
        subs=source["subgroup_counts"](t,degrees,q)
        coeff=(projection(8,subs)+q**4*corrections.get(label(t),0))*reciprocal%modulus
        for s,n in subs.items():
            if s!=t:
                samples[s]+=n*coeff
    for j,types in enumerate(levels[:8]):
        for t in types:
            c=(-1)**j*arithmetic["centralizer"](q,degrees,t)
            subs=source["subgroup_counts"](t,degrees,q)
            if (samples[t]*c-q**28*projection(j,subs))%modulus:
                raise ArithmeticError(("labelled lower injection",q,j,t))
    print(f"q={q}: all {len(levels[8])} labelled octic types and {sum(map(len,levels[:8]))} lower injections",flush=True)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--direct",nargs="*",type=int,default=[])
    args=parser.parse_args()
    with gzip.open(here/"rank-eight-fourth-common.json.gz","rt",encoding="ascii") as stream:
        data=json.load(stream)
    for p in (0,2,3,5,7):
        check(data.get(str(p),data["generic"]),p)
        print(f"{p or 'generic'}: all {len(tops)} upper and {len(lower)} lower source profiles",flush=True)
    for q in args.direct:
        direct(q,data["generic"])
