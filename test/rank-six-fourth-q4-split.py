"""Verify integral relations on the 16 signed orbit sums for two scalar labels."""

from collections import Counter
from fractions import Fraction
from functools import cache
from math import gcd
from pathlib import Path
from runpy import run_path
import argparse
import json


HERE = Path(__file__).resolve().parent
hall = run_path(str(HERE/"rank-six-fourth-q4.py"))
add, multiply, term = (hall[k] for k in ("add", "multiply", "term"))
profiles, key, centralizer, inverse, mark_sum = (
    hall[k] for k in ("profiles", "key", "centralizer", "inverse", "mark_sum")
)
items = [(name, s) for name, degree in hall["WEIGHT"].items() for s in profiles(degree)]
mark_keys = [name+":"+key(t) for name, t in items]
source = list(profiles(6))
small = [(i, t) for i in range(6) for t in profiles(i)]
target = mark_keys.index("t:3/-")


def coefficient(a, i):
    return a[i] if i < len(a) else 0


@cache
def top_entry(s, t, j):
    a = mark_sum(s, t, False)
    if not a:
        return ()
    vs, cs = centralizer(s)
    vt, ct = centralizer(t)
    return multiply(term(15 + vt - vs, (-1)**(j+1)), multiply(a, multiply(ct, inverse(cs))))


def check_column(certificate, power=4, added=None):
    """Compute 120 times the denominator times each projected relation."""
    wanted = mark_keys.index(certificate["mark"])
    den = certificate["denominator"]
    pols = {key(t): tuple(certificate["inputs"].get(key(t), ())) for j, t in small}
    if set(certificate["inputs"]) - set(pols):
        raise ArithmeticError("unrecognized lower source")
    support = [(j, t, pols[key(t)]) for j, t in small if pols[key(t)]]
    tops = {}
    for s in source:
        v = ()
        for j,t,a in support:
            v = add(v, multiply(a, top_entry(s,t,j)))
        if any(v[:15]):
            raise ArithmeticError(("nonintegral top",key(s)))
        tops[s] = v[15:]
    out = []
    for i, (name,t) in enumerate(items):
        lo,hi = hall["PAIRS"][name]
        z = ()
        for j,mu,a in support:
            if j in (lo,hi):
                z = add(z, multiply(a,mark_sum(mu,t,True)),1 if j==lo else -1)
        if hi == 6:
            for s,a in tops.items():
                if a:
                    z = add(z, multiply(a,mark_sum(s,t,True)),-1)
        if added:
            z = add(z, multiply(term(power,120), added(certificate, name, t)))
        if any(z[:power]) or coefficient(z,power) != 120*den*int(i==wanted):
            raise ArithmeticError(("incorrect leading matrix",certificate["mark"],mark_keys[i]))
        out.append(z)
    return out


def valuation(n,p):
    power = 0
    while not n%p:
        n //= p
        power += 1
    return power


def inverse_mod(matrix, p):
    size = len(matrix)
    a = [row + [int(i == j) for j in range(size)] for i, row in enumerate(matrix)]
    for j in range(size):
        pivot = next((k for k in range(j, size) if a[k][j]), None)
        if pivot is None:
            raise ArithmeticError("singular normalized relation matrix")
        a[j], a[pivot] = a[pivot], a[j]
        unit = pow(a[j][j], -1, p)
        a[j] = [unit*x % p for x in a[j]]
        for k in range(size):
            if k != j and a[k][j]:
                a[k] = [(x-a[k][j]*y) % p for x, y in zip(a[k], a[j])]
    return [row[size:] for row in a]


def normalized_matrix(cols, p, f, power=4):
    q, rows = p**f, []
    for name in mark_keys:
        den, col = cols[name]
        w = valuation(120*den, p)
        modulus = p**(w+1)
        row = []
        for v in col:
            # Higher Taylor coefficients automatically vanish modulo p^(w+1).
            residue = sum(coefficient(v, power+h)*q**h for h in range(w//f+1)) % modulus
            quotient, remainder = divmod(residue, p**w)
            if remainder:
                raise ArithmeticError(("nonintegral matrix entry", q, name))
            row.append(quotient * pow(120*den//p**w, -1, p) % p)
        rows.append(row)
    return rows


def audit(case, certs, prime_list):
    cols = {c["mark"]: (c["denominator"], check_column(c)) for c in certs}
    if len(certs) != len(mark_keys) or set(cols) != set(mark_keys):
        raise ArithmeticError("incomplete square certificate")
    if case == "generic":
        for den, col in cols.values():
            residue = den
            while gcd(residue,6) > 1:
                residue //= gcd(residue,6)
            if residue != 1:
                raise ArithmeticError("uncovered generic denominator prime")
    for p in prime_list:
        bad_rows = [j for j,k in enumerate(mark_keys) if cols[k][0] % p == 0]
        if any(valuation(cols[k][0], p) > int(p == 2) for k in mark_keys) or target in bad_rows:
            raise ArithmeticError("insufficient integral source relations")
        a = max(valuation(120*d, p) for d, col in cols.values())
        for f in range(1,a+1):
            inv = inverse_mod(normalized_matrix(cols, p, f), p)
            if any(inv[target][j] for j in bad_rows):
                raise ArithmeticError(("nonintegral coordinates of the target", p, f))
        print(f"{case}: 16 independent leading rows; p={p}, checked f=1..{a} and the identity for f>{a}")
    return cols


def labelled_check(q, certs, expected):
    """Reproduce the normalized relations on the individually labelled source types."""
    third = run_path(str(HERE.parent/"tools"/"third-boundary.py"))
    arith = third["arithmetic"]
    if not third["prime_power"](q):
        raise ValueError("a prime power is required")
    p = min(arith["prime_divisors"](q))
    f = valuation(q, p)
    case = str(p) if p in (2, 3) else "generic"
    cols = expected[case]
    normalized = normalized_matrix(cols, p, f)
    replay = {c["mark"]:c for c in certs[case]}
    degrees = arith["orbit_degrees"](q, 6)
    levels = arith["class_types"](degrees, 6)
    sizes = {t:j for j, group in enumerate(levels) for t in group}

    @cache
    def labels(t):
        local = {i:tuple(sorted((n for k,n in t if k == i), reverse=True)) for i,n in t}
        a, b = local.pop(0, ()), local.pop(1, ())
        rest = tuple(sorted((degrees[i], part) for i,part in local.items()))
        return ((a > b) - (b > a), key((max(a,b), min(a,b), rest)))

    @cache
    def counts(t):
        return third["subgroup_counts"](t, degrees, q)

    @cache
    def cent(t):
        return arith["centralizer"](q, degrees, t)

    for ic,name in enumerate(mark_keys):
        cert = replay[name]
        values = {k:sum(v*q**h for h,v in enumerate(poly)) for k,poly in cert["inputs"].items()}
        relation = {t: labels(t)[0]*values.get(labels(t)[1],0)
                    for j,group in enumerate(levels[:6]) for t in group}
        for s in levels[6]:
            z = sum((-1)**sizes[t]*cent(t)*w*relation.get(t,0) for t,w in counts(s).items() if sizes[t]<6)
            relation[s] = Fraction(-z,cent(s))
            if relation[s].denominator % p == 0:
                raise ArithmeticError(("nonintegral top relation",q,s))
        totals = Counter()
        for mu,z in relation.items():
            if not z:
                continue
            for family,(lo,hi) in hall["PAIRS"].items():
                j = sizes[mu]
                if j in (lo,hi):
                    for t,w in counts(mu).items():
                        if sizes[t] == hall["WEIGHT"][family]:
                            totals[family,t] += (1 if j==lo else -1)*z*w
        for family,w in hall["WEIGHT"].items():
            for t in levels[w]:
                sign,idx = labels(t)
                got = Fraction(totals[family,t],cert["denominator"]*q**4)
                want = sign*normalized[ic][mark_keys.index(family+":"+idx)] if sign else 0
                if got.denominator % p == 0 or (got.numerator-want*got.denominator) % p:
                    raise ArithmeticError(("labelled relation mismatch", q, name, family, t))
    print(f"q={q}: all 16 relations checked on {len(levels[6])} labelled rank-six classes")


if __name__ == "__main__":
    certs = json.loads((HERE/"rank-six-fourth-q4-split.json").read_text(encoding="utf-8"))
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--direct", nargs="*", type=int, default=[])
    args = parser.parse_args()
    calculated = {k:audit(k, certs[k], primes) for k,primes in (("generic",[5]),("2",[2]),("3",[3]))}
    for q in args.direct:
        labelled_check(q, certs, calculated)
    print("All q: q^4 kills the difference of the two single-block cubic marks.")
