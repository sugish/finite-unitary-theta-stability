"""Evaluate the two scalar families and the common rank-seven coordinate modulo q³."""

from collections import Counter, defaultdict
from functools import cache
import gzip
import json
from math import gcd
from pathlib import Path
from runpy import run_path


here = Path(__file__).resolve().parent
shared = run_path(str(here / "rank-six-fourth-local-tests.py"))


@cache
def tables(q):
    with gzip.open(here.parent / "test" / "rank-seven-fourth-standard.json.gz","rt",encoding="ascii") as f:
        data = json.load(f)
    case = "2" if q%2==0 else "3" if q%3==0 else "generic"
    modulus = q**3
    result = []
    for i in range(3):
        cert = data[case][str(i)]
        inverse = pow(cert["denominator"],-1,modulus)
        result.append({label:inverse*sum(c*q**j for j,c in enumerate(poly))%modulus
                       for label,poly in cert["marks"].items()})
    return result


def profile(mark,pin):
    d = sum(e*k for e,i,k in mark)
    parts = defaultdict(list)
    for e,i,k in reversed(mark):
        parts[e,i].append(k)
    local = parts.pop((1,pin),())
    code = lambda part: "".join(map(str,part)) or "-"
    other = sorted((degree,tuple(t)) for (degree,_),t in parts.items())
    return ("x","y","z","t")[d]+":"+"/".join([code(local)]+[f"{e}:{code(t)}" for e,t in other])


def cube_order(q, terms):
    """Order of a signed combination in the 2q+1 marked coordinates; base scalar is 0."""
    modulus = q**3
    rows = tables(q)
    counts = Counter()
    occupied = {0}
    for n,t in terms:
        if not n:
            continue
        shape = tuple(sorted(t))
        occupied.update(i for d,i,k in shape if d==1)
        for sub,value in shared["submarks"](q,shape).items():
            counts[sub] += n*value
    # A single label represents all nonbase labels absent from every input.
    missing = next((i for i in range(1,q+1) if i not in occupied),None)
    if missing is not None:
        occupied.add(missing)
    divisor = modulus
    for pin in sorted(occupied):
        marked = [(profile(t,pin),v) for t,v in counts.items() if v]
        for row in ([rows[2]] if pin==0 else rows[:2]):
            divisor = gcd(divisor,sum(v*row.get(k,0) for k,v in marked))
    return modulus//divisor
