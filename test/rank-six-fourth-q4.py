"""Verify the q^4 scalar detectors by signed Hall polynomials in the field size."""

from collections import Counter
from functools import cache
from itertools import permutations
from math import factorial, prod
from pathlib import Path
from runpy import run_path
import argparse
import json


# The direct-summand certificate uses coefficients through 15+4+4.
LIMIT = globals().get("LIMIT", 24)
ZERO = ()
ONE = (1,)


def trim(a):
    a = list(a[:LIMIT])
    while a and a[-1] == 0:
        a.pop()
    return tuple(a)


def add(a, b, m=1):
    return trim([(a[j] if j < len(a) else 0) + m*(b[j] if j < len(b) else 0)
                 for j in range(max(len(a), len(b)))])


def multiply(a, b):
    if not a or not b:
        return ZERO
    v = [0]*min(LIMIT, len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b[:LIMIT-i]):
                v[i+j] += x*y
    return trim(v)


def term(n, a=1):
    return (0,)*n + (a,) if a and n < LIMIT else ZERO


@cache
def inverse(a):
    if abs(a[0]) != 1:
        raise ArithmeticError("nonunit polynomial denominator")
    v = [a[0]]
    for i in range(1, LIMIT):
        v.append(-a[0]*sum(a[j]*v[i-j] for j in range(1, min(i+1, len(a)))))
    return trim(v)


@cache
def partitions(n, largest=6):
    if not n:
        return ((),)
    return tuple((j,) + tail for j in range(1, min(n, largest)+1)
                 for tail in partitions(n-j, j))


ATOMS = sorted((d, part) for n in range(1, 7) for d in range(1, n+1)
               if n % d == 0 for part in partitions(n//d))


@cache
def residual_groups(n, start=0):
    if not n:
        return ((),)
    return tuple((ATOMS[i],) + tail for i in range(start, len(ATOMS))
                 if (size := ATOMS[i][0]*sum(ATOMS[i][1])) <= n
                 for tail in residual_groups(n-size, i))


def profiles(n):
    for i in range(n+1):
        for j in range(n-i+1):
            for a in partitions(i):
                for b in partitions(j):
                    if a <= b:
                        continue
                    for rest in residual_groups(n-i-j):
                        yield (a, b, rest)


def key(shape):
    a, b, rest = shape
    encode = lambda parts: "".join(str(i) for i in parts) or "-"
    return "/".join([encode(a), encode(b)] + [f"{d}:{encode(t)}" for d, t in rest])


@cache
def gaussian(n, k):
    if k < 0 or k > n:
        return ZERO
    if k == 0 or k == n:
        return ONE
    return add(gaussian(n-1, k), multiply(term(n-k), gaussian(n-1, k-1)))


@cache
def subgroup(d, ambient, sub):
    if len(sub) > len(ambient) or any(a > b for a, b in zip(sub, ambient)):
        return ZERO
    v, power = ONE, 0
    for i in range(1, max(sub, default=0)+1):
        h = sum(k >= i for k in ambient)
        t = sum(k >= i for k in sub)
        u = sum(k > i for k in sub)
        v = multiply(v, gaussian(h-u, t-u))
        power += u*(h-t)
    result = ZERO
    for j, c in enumerate(v):
        degree = d*(j+power)
        result = add(result, term(degree, (-1)**degree*c))
    return result


@cache
def fixed_points(d):
    """d times the number of free degree-d labels, in Z[q]."""
    p = add(term(d), ((-1)**(d+1),))
    for j in range(1, d):
        if d % j == 0:
            p = add(p, fixed_points(j), -1)
    return p


@cache
def matching(d, larger, smaller):
    v = ZERO
    for slots in permutations(larger, len(smaller)):
        z = ONE
        for big, small in zip(slots, smaller):
            z = multiply(z, subgroup(d, big, small))
        v = add(v, z)
    return v


@cache
def grouped(shape):
    return tuple(tuple(p for e, p in shape[2] if e == d) for d in range(1, 7))


@cache
def mark_sum(ambient, sub, sum_ambient):
    """Sum B over submodule labels or 120 times the sum over ambient labels."""
    a, b, _ = ambient
    i, j, _ = sub
    v = add(multiply(subgroup(1, a, i), subgroup(1, b, j)),
            multiply(subgroup(1, a, j), subgroup(1, b, i)), -1)
    denom = 1
    for d, (big, small) in enumerate(zip(grouped(ambient), grouped(sub)), 1):
        if not v or len(small) > len(big):
            return ZERO
        if not big:
            continue
        v = multiply(v, matching(d, big, small))
        slots = big if sum_ambient else small
        denom *= prod(factorial(n) for n in Counter(slots).values())
        if sum_ambient:
            inventory = add(fixed_points(d), (-2,)) if d == 1 else fixed_points(d)
            for k in range(len(small), len(big)):
                v = multiply(v, add(inventory, (-d*k,)))
                denom *= d
    if sum_ambient:
        scale, rem = divmod(120, denom)
        if rem:
            raise ArithmeticError(("orbit denominator", denom))
        return tuple(scale*c for c in v)
    if any(x % denom for x in v):
        raise ArithmeticError("submodule assignments with equal slots did not cancel")
    return tuple(x//denom for x in v)


@cache
def centralizer(shape):
    degree, unit = 0, ONE
    for d, part in ((1, shape[0]), (1, shape[1]), *shape[2]):
        counts = Counter(part)
        squares = sum(sum(k >= j for k in part)**2 for j in range(1, max(part, default=0)+1))
        degree += d*(squares - sum(n*(n+1)//2 for n in counts.values()))
        for n in counts.values():
            for j in range(1, n+1):
                unit = multiply(unit, add(term(d*j), ((-1)**(d*j+1),)))
    return degree, unit


PAIRS = {"y": (3, 6), "v": (4, 5), "z": (4, 6), "t": (5, 6)}
WEIGHT = {"y": 1, "v": 1, "z": 2, "t": 3}


def check(data, power=4):
    marks = [(name, t, tuple(data["marks"].get(f"{name}:{key(t)}", [])))
             for name, k in WEIGHT.items() for t in profiles(k)]

    def projected(j, shape):
        v = ZERO
        for name, t, poly in marks:
            lo, hi = PAIRS[name]
            if j in (lo, hi) and poly:
                v = add(v, multiply(poly, mark_sum(shape, t, False)), 1 if j == lo else -1)
        return v

    sources = list(profiles(6))
    keys = {key(s) for s in sources}
    if len(keys) != 211 or len(marks) != 16:
        raise ArithmeticError("unexpected signed orbit enumeration")
    for cert in data["certificates"]:
        mark_values = data["marks"] | cert.get("additional_marks", {})
        marks = [(name, t, tuple(mark_values.get(f"{name}:{key(t)}", [])))
                 for name, k in WEIGHT.items() for t in profiles(k)]
        if power == 4:
            on_diagonal = projected(6, ((4,), (2,), ()))
            long_only = projected(6, ((4,), (), ((1, (2,)),)))
            short_only = projected(6, ((2,), (), ((1, (4,)),)))
            if (not on_diagonal or on_diagonal[0] != -1 or not long_only or long_only[0] != -1
                    or (short_only and short_only[0])):
                raise ArithmeticError("failure of the scalar witness determinant")
        else:
            corner = mark_values.get("t:11/1", [0])[0]
            double_only = mark_values.get("t:11/-/1:1", [0])[0]
            line_only = mark_values.get("t:1/-/1:11", [0])[0]
            if corner - double_only + line_only != -1:
                raise ArithmeticError("failure of the triangle witness determinant")
        denominator = cert["denominator"]
        residue = cert["residue"]
        if set(residue) - keys:
            raise ArithmeticError("unknown source profile")
        numerator = {s: add(multiply((denominator,), projected(6, s)),
                            multiply(term(power), tuple(residue.get(key(s), [])))) for s in sources}
        count = 0
        for j in range(6):
            for t in profiles(j):
                w = multiply(term(15, -120*denominator), projected(j, t))
                tv, tu = centralizer(t)
                for s in sources:
                    z = mark_sum(s, t, True)
                    if not z:
                        continue
                    sv, su = centralizer(s)
                    term_shift = 15+tv-sv
                    if term_shift < 0:
                        raise ArithmeticError("uncleared centralizer power")
                    coeff = multiply(tu, inverse(su))
                    z = multiply(multiply(z, coeff), numerator[s])
                    w = add(w, multiply(term(term_shift, (-1)**j), z))
                cutoff = 15+power
                if any(w[:cutoff]):
                    raise ArithmeticError(("surviving coefficient", power, cert["primes"], key(t)))
                for h in range(3):
                    coeff = w[cutoff+h] if len(w)>cutoff+h else 0
                    for p in cert["primes"]:
                        if denominator % p == 0:
                            raise ArithmeticError("a certificate denominator is a nonunit")
                        valuation = {2:3, 3:1, 5:1}[p]
                        if coeff % p**max(0, valuation-h):
                            raise ArithmeticError(("small-prime coefficient", p, h, key(t)))
                count += 1
        print(f"211 source profiles, 16 marks, {count} lower profiles; primes {cert['primes'] or 'above five'}")
    if sorted(p for cert in data["certificates"] for p in cert["primes"]) != [2,3,5]:
        raise ArithmeticError("incomplete small-prime coverage")
    if not any(not cert["primes"] and 120 % cert["denominator"] == 0 for cert in data["certificates"]):
        raise ArithmeticError("incomplete large-prime coverage")
    print(("The q scalar maps" if power == 4 else "The scalar triangle maps")
          + " have witness matrix -I modulo q.")

def direct(data, q, power=4):
    """Use actual labelled classes and ordinary integer arithmetic at one field size."""
    third = run_path(str(Path(__file__).resolve().parents[1] / "tools" / "third-boundary.py"))
    if not third["prime_power"](q):
        raise ValueError("expected a prime power")
    arith = third["arithmetic"]
    p = min(arith["prime_divisors"](q))
    cert = next(v for v in data["certificates"]
                if p in v["primes"] or (p>5 and not v["primes"]))
    denominator = cert["denominator"]
    marks = data["marks"] | cert.get("additional_marks", {})
    degrees = arith["orbit_degrees"](q, 6)
    levels = arith["class_types"](degrees, 6)
    sizes = {v: i for i, layer in enumerate(levels) for v in layer}

    def at(poly):
        return sum(a*q**j for j, a in enumerate(poly))

    @cache
    def actual(shape):
        items = {i: tuple(sorted((j for k,j in shape if k == i), reverse=True))
                 for i in {i for i,j in shape}}
        a, b = items.pop(0, ()), items.pop(1, ())
        rest = tuple(sorted((degrees[i], part) for i, part in items.items()))
        return (1 if a>b else -1 if b>a else 0), key((max(a,b), min(a,b), rest))

    def proj(j, subs):
        result = 0
        for name,(fr,to) in PAIRS.items():
            if j not in (fr,to):
                continue
            for sub, count in subs.items():
                if sizes[sub] == WEIGHT[name]:
                    sign, ident = actual(sub)
                    result += (1 if j == fr else -1)*count*sign*at(marks.get(name+":"+ident, ()))
        return result

    period = q**(15+power)
    accum = Counter()
    for s in levels[6]:
        signs, ident = actual(s)
        if not signs:
            continue
        subs = third["subgroup_counts"](s, degrees, q)
        num = denominator*proj(6,subs)+q**power*signs*at(cert["residue"].get(ident, []))
        c = arith["centralizer"](q, degrees, s)
        cp = third["primary_part"](c, p)
        scaled = num*(q**15//cp)*pow(c//cp, -1, period)%period
        for t,v in subs.items():
            if sizes[t] < 6:
                accum[t] += scaled*v
    for j,layer in enumerate(levels[:6]):
        for t in layer:
            e = (-1)**j*arith["centralizer"](q, degrees, t)
            expected = denominator*q**15*proj(j, third["subgroup_counts"](t,degrees,q))
            if (accum[t]*e-expected)%period:
                raise ArithmeticError(("direct labelled-source verification",q,t))
    print(f"q={q}: {len(levels[6])} labelled source classes, "
          f"{sum(len(v) for v in levels[:6])} lower injections agree modulo q^{power}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--direct", nargs="*", type=int, default=[])
    parser.add_argument("--cube", action="store_true", help="check the three-line-cycle certificate modulo q^3")
    args = parser.parse_args()
    power = 3 if args.cube else 4
    filename = f"rank-six-fourth-q{power}.json"
    data = json.loads(Path(__file__).with_name(filename).read_text(encoding="utf-8"))
    check(data, power)
    for field in args.direct:
        direct(data, field, power)
