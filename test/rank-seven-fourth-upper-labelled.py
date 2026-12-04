"""Compare the square and cubic upper certificates with labelled rank-seven source rows."""

import argparse
from collections import Counter, defaultdict
from functools import cache
import gzip
import json
from pathlib import Path
from runpy import run_path


here = Path(__file__).resolve().parent
symbolic = run_path(str(here / "rank-seven-fourth-upper.py"))
fourth = run_path(str(here.parent / "tools" / "fourth-boundary.py"))
source = fourth["third"]
arithmetic = source["arithmetic"]


def evaluate(poly, q):
    value = 0
    for coefficient in reversed(poly):
        value = q*value+coefficient
    return value


def check(q, power, all_rows):
    p = next(arithmetic["prime_divisors"](q))
    degrees = arithmetic["orbit_degrees"](q, 7)
    levels = arithmetic["class_types"](degrees, 7)
    modulus = q**power*p*p
    with gzip.open(here / "rank-seven-fourth-upper-one.json.gz", "rt", encoding="ascii") as f:
        data = json.load(f)
    certs = data.get(f"{power}:{p}", data[f"{power}:0"])
    targets = list(certs) if all_rows else ["u:-", "v:1", "z:-/1:1/1:1", "t:3", "t:-/3:1"]

    @cache
    def profile(t):
        local = defaultdict(list)
        for i, k in t:
            local[i].append(k)
        pinned = tuple(sorted(local.pop(0, []), reverse=True))
        rest = tuple(sorted((degrees[i], tuple(sorted(part, reverse=True))) for i,part in local.items()))
        return (pinned,),rest

    marks = [(d,t) for d in (1,2,3) for t in levels[d]]
    positions = [("x",()), ("u",())]
    for d,t in marks:
        positions.extend((k,t) for k in {1: ("y","v"), 2: ("z",), 3: ("t",)}[d])
    lower = {}
    for j in range(7):
        for t in levels[j]:
            counts = source["subgroup_counts"](t, degrees, q)
            row = fourth["paired_row"](j, 7, counts, marks)
            centralizer = (-1)**j*arithmetic["centralizer"](q, degrees, t)
            lower[t] = symbolic["key"](profile(t)), centralizer, [(i,z) for i,z in enumerate(row) if z]

    def source_rows():
        for t in levels[7]:
            counts = source["subgroup_counts"](t, degrees, q)
            row = fourth["paired_row"](7, 7, counts, marks)
            centralizer = arithmetic["centralizer"](q, degrees, t)
            power = source["primary_part"](centralizer, p)
            signed = Counter()
            for s,z in counts.items():
                if s != t:
                    label, unit, _ = lower[s]
                    signed[label] += unit*z
            yield signed, power, pow(centralizer//power,-1,modulus), [(i,z) for i,z in enumerate(row) if z]

    targets_data = []
    for target in targets:
        polys = certs[target]["inputs"]
        coeff = {label:evaluate(poly,q) for label,poly in polys.items()}
        out = [0]*len(positions)
        for label, _, row in lower.values():
            value = coeff.get(label,0)
            for i,z in row:
                out[i] += value*z
        if power == 2:
            for i,(kind,t) in enumerate(positions):
                h = symbolic["highs"](1,kind,profile(t))
                out[i] += q*q*sum(coeff.get(f"high{j}",0)*evaluate(v,q) for j,v in enumerate(h))
        targets_data.append((target, coeff, out))

    for signed, centralizer_power, inv, row in source_rows():
        for target, coeff, out in targets_data:
            numerator = sum(z*coeff.get(label,0) for label,z in signed.items())
            quotient, rem = divmod(numerator, centralizer_power)
            if rem:
                raise ArithmeticError((q, target, "nonintegral labelled top coefficient"))
            top = quotient*inv % modulus
            for i,z in row:
                out[i] += top*z

    factor = symbolic["scale"]
    factor_power = source["primary_part"](factor,p)
    for target, coeff, out in targets_data:
        _, row = symbolic["row"](1,power,target,certs[target])
        raw = dict(zip(symbolic["inventories"](1)[1],row))
        for i,(kind,t) in enumerate(positions):
            # Compare after clearing the common ambient-orbit factor, with its p-valuation retained.
            value = evaluate(raw[kind+":"+symbolic["key"](profile(t))],q)
            if (value-factor*out[i]) % (modulus*factor_power):
                raise ArithmeticError((q, target, i, "compressed/labelled mismatch"))
    print(f"q={q}, upper power {power}: {len(targets)} certificate rows, {len(levels[7])} labelled sources, "
          f"{len(positions)} finite marks checked modulo {modulus}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("q", type=int, nargs="+")
    parser.add_argument("--all-rows", action="store_true")
    args = parser.parse_args()
    for q in args.q:
        if not source["prime_power"](q) or q < 3:
            parser.error("prime powers q >= 3 are required")
        for power in (2,3):
            check(q,power,args.all_rows)
