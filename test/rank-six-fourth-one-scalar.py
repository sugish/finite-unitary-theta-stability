"""Check square-order relations on marked orbit sums with one distinguished scalar."""

from collections import Counter
from functools import cache
from math import factorial, gcd, prod
from pathlib import Path
from runpy import run_path
import gzip
import json


HERE = Path(__file__).resolve().parent
hall = run_path(str(HERE / "rank-six-fourth-q4.py"))
split = run_path(str(HERE / "rank-six-fourth-q4-split.py"))
add, mul, term = (hall[k] for k in ("add", "multiply", "term"))
parts, others = hall["partitions"], hall["residual_groups"]
weight = {"x": 0, "y": 1, "v": 1, "z": 2, "t": 3}
pairs = {"x": (2, 6), **hall["PAIRS"]}
scaling = factorial(6)


def profiles(n):
    return [(a, r) for i in range(n+1) for a in parts(i) for r in others(n-i)]


def key(profile):
    a, rest = profile
    encode = lambda partition: "".join(map(str, partition)) or "-"
    return "/".join([encode(a)] + [f"{d}:{encode(part)}" for d, part in rest])


@cache
def aut(profile):
    a, r = profile
    return hall["centralizer"]((a, (), r))


@cache
def count(large, small, over_large):
    """At fixed small type return 720 times the ambient sum, else the subtype sum."""
    a, larger = large
    b, smaller = small
    coeff = hall["subgroup"](1, a, b)
    divisor = 1
    for degree in range(1, 7):
        big = tuple(t for d,t in larger if d == degree)
        tiny = tuple(t for d,t in smaller if d == degree)
        if not coeff or len(big) < len(tiny):
            return ()
        if not big:
            continue
        coeff = mul(coeff, hall["matching"](degree, big, tiny))
        slots = big if over_large else tiny
        divisor *= prod(factorial(k) for k in Counter(slots).values())
        if over_large:
            available = hall["fixed_points"](degree)
            for k in range(len(tiny), len(big)):
                coeff = mul(coeff, add(available, (-degree * (k + int(degree == 1)),)))
                divisor *= degree
    if over_large:
        quotient, rem = divmod(scaling, divisor)
        if rem:
            raise ArithmeticError(("orbit denominator", divisor))
        return tuple(v * quotient for v in coeff)
    if any(v % divisor for v in coeff):
        raise ArithmeticError("nonintegral subtype polynomial")
    return tuple(v // divisor for v in coeff)


lower = {key(t): (j,t) for j in range(6) for t in profiles(j)}
sources = profiles(6)
marked = {name + ":" + key(t): (name,t) for name,j in weight.items() for t in profiles(j)}
keys = list(marked)


@cache
def top_coefficient(s, t, j):
    v, u = aut(s)
    w, z = aut(t)
    r = mul(count(s, t, False), mul(z, hall["inverse"](u)))
    return mul(term(15+w-v, (-1)**(j+1)), r)


def high(shape):
    """Coefficient in (q+1)t_J3(a) minus the sum of all single-block scalar triples."""
    a, rest = shape
    if a == (3,) and not rest:
        return (0, 1)
    if not a and rest == ((1,(3,)),):
        return (-1,)
    return ()


def check_relation(target, cert):
    den = cert["denominator"]
    if den < 1 or set(cert["inputs"]) - (set(lower) | {"high"}):
        raise ArithmeticError("unrecognized coefficient")
    polys = [(j, t, tuple(cert["inputs"][k])) for k,(j,t) in lower.items() if k in cert["inputs"]]
    top = {}
    for s in sources:
        raw = ()
        for j,t,poly in polys:
            raw = add(raw, mul(poly, top_coefficient(s,t,j)))
        if any(raw[:15]):
            raise ArithmeticError(("nonintegral top coefficient", target, key(s)))
        if raw[15:]:
            top[s] = raw[15:]
    row = []
    for k,(name,t) in marked.items():
        low, hi = pairs[name]
        v = ()
        for j,s,poly in polys:
            if j in (low,hi):
                v = add(v, mul(poly, count(s,t,True)), 1 if j == low else -1)
        if hi == 6:
            for s,poly in top.items():
                v = add(v, mul(poly, count(s,t,True)), -1)
        if name == "t" and "high" in cert["inputs"]:
            v = add(v, mul(term(2, scaling), mul(high(t), tuple(cert["inputs"]["high"]))))
        if any(v[:2]) or split["coefficient"](v,2) != int(k == target) * den * scaling:
            raise ArithmeticError(("incorrect leading marked row", target, k))
        row.append(v)
    return den, row


def allowed(name):
    kind,t = marked[name]
    a,r = t
    if kind != "t":
        return True
    return not (
        (len(a) <= 1 and all(length == 1 for length in a)
         and all(d == 1 and part == (1,) for d,part in r) and len(r)+bool(a) == 3)
        or (a in ((),(1,)) and (2,(1,)) in r)
    )


def run():
    with gzip.open(HERE / "rank-six-fourth-one-scalar.json.gz", "rt", encoding="ascii") as stream:
        data = json.load(stream)
    if set(data) != {"generic","2","3","5"}:
        raise ArithmeticError("missing characteristic case")
    for case, certs in data.items():
        if set(certs) != set(keys):
            raise ArithmeticError("missing profile row")
        rows = [check_relation(k,certs[k]) for k in keys]
        if case == "generic":
            for d,_ in rows:
                while gcd(d,30)>1:
                    d //= gcd(d,30)
                if d != 1:
                    raise ArithmeticError("uncovered generic prime")
            print("p > 5: all 29 normalized relation rows have identity leading matrix.")
            continue
        p = int(case)
        bad = [i for i,(d,_) in enumerate(rows) if d % p == 0]
        if any(split["valuation"](d,p) > int(p==2) for d,_ in rows):
            raise ArithmeticError("source denominator needs additional precision")
        targets = [i for i,k in enumerate(keys) if p != 2 or allowed(k)]
        if set(targets) & set(bad):
            raise ArithmeticError("nonintegral source at a required target")
        guard = max(split["valuation"](scaling*d,p) for d,_ in rows)
        for f in range(2 if p == 2 else 1, guard+1):
            q = p**f
            mat = []
            for d, row in rows:
                v = split["valuation"](scaling*d,p)
                unit = scaling*d//p**v
                line = []
                for poly in row:
                    value = sum(split["coefficient"](poly, 2+h)*q**h for h in range(v//f+1))
                    red, rem = divmod(value, p**v)
                    if rem:
                        raise ArithmeticError(("nonintegral normalized relation", q))
                    line.append(red * pow(unit, -1, p) % p)
                mat.append(line)
            inverse = split["inverse_mod"](mat,p)
            if any(inverse[i][j] for i in targets for j in bad):
                raise ArithmeticError(("nonintegral inverse on a required profile", q))
        print(f"p={p}: {len(targets)} individual profiles certified; "
              f"normalized relation matrix checked through extension degree {guard}.")
    return True


if __name__ == "__main__":
    run()
