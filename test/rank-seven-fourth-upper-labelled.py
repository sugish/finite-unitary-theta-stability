"""Compare the square and cubic upper certificates with individually labelled source rows."""

import argparse
from collections import Counter, defaultdict
from functools import cache
import gzip
import json
from pathlib import Path
from runpy import run_path


here = Path(__file__).resolve().parent
fourth = run_path(str(here.parent / "tools" / "fourth-boundary.py"))
source = fourth["third"]
arithmetic = source["arithmetic"]


def evaluate(poly, q):
    value = 0
    for coefficient in reversed(poly):
        value = q*value+coefficient
    return value


def check(q, power, all_rows, rank, cubic_pin=False):
    if rank == 8:
        upper = run_path(str(here / "rank-eight-fourth-upper.py"))
        symbolic = upper["cubic" if cubic_pin else "shared"]
        highs = upper["scalar_cubic_marks" if cubic_pin else "upper_marks"]
    else:
        symbolic = run_path(str(here / "rank-seven-fourth-upper.py"))
        highs = symbolic["highs"]
    p = next(arithmetic["prime_divisors"](q))
    degrees = arithmetic["orbit_degrees"](q, rank)
    levels = arithmetic["class_types"](degrees, rank)
    modulus = q**power*p*p
    rank_word = {7: "seven", 8: "eight"}[rank]
    family = "cubic" if cubic_pin else "one"
    pin_count = 2 if cubic_pin else 1
    with gzip.open(here / f"rank-{rank_word}-fourth-upper-{family}.json.gz", "rt", encoding="ascii") as f:
        data = json.load(f)
    certs = data.get(f"{power}:{p}", data[f"{power}:0"])
    targets = list(certs) if all_rows or cubic_pin else ["u:-", "v:1", "z:-/1:1/1:1", "t:3", "t:-/3:1"]

    @cache
    def profile(t):
        local = defaultdict(list)
        for i, k in t:
            local[i].append(k)
        reserved = (0, degrees.index(3)) if cubic_pin else (0,)
        pinned = tuple(tuple(sorted(local.pop(i, []), reverse=True)) for i in reserved)
        rest = tuple(sorted((degrees[i], tuple(sorted(part, reverse=True))) for i,part in local.items()))
        return pinned,rest

    marks = [(d,t) for d in (1,2,3) for t in levels[d]]
    positions = [("x",()), ("u",())]
    for d,t in marks:
        positions.extend((k,t) for k in {1: ("y","v"), 2: ("z",), 3: ("t",)}[d])
    lower = {}
    for j in range(rank):
        for t in levels[j]:
            counts = source["subgroup_counts"](t, degrees, q)
            row = fourth["paired_row"](j, rank, counts, marks)
            centralizer = (-1)**j*arithmetic["centralizer"](q, degrees, t)
            lower[t] = symbolic["key"](profile(t)), centralizer, [(i,z) for i,z in enumerate(row) if z]

    def source_rows():
        for t in levels[rank]:
            counts = source["subgroup_counts"](t, degrees, q)
            row = fourth["paired_row"](rank, rank, counts, marks)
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
                h = highs(pin_count,kind,profile(t))
                orders = (2,0) if cubic_pin else [2]*len(h)
                out[i] += sum(q**orders[j]*coeff.get(f"high{j}",0)*evaluate(v,q) for j,v in enumerate(h))
        targets_data.append((target, coeff, out))

    for signed, centralizer_power, inv, row in source_rows():
        for target, coeff, out in targets_data:
            numerator = sum(z*coeff.get(label,0) for label,z in signed.items())
            quotient, rem = divmod(numerator, centralizer_power)
            if rem:
                raise ArithmeticError((q, target, "nonintegral labelled top coefficient"))
            top = (-1)**(rank+1)*quotient*inv % modulus
            for i,z in row:
                out[i] += top*z

    factor = symbolic["scale"]
    factor_power = source["primary_part"](factor,p)
    for target, coeff, out in targets_data:
        _, row = symbolic["row"](pin_count,power,target,certs[target])
        raw = dict(zip(symbolic["inventories"](pin_count)[1],row))
        for i,(kind,t) in enumerate(positions):
            # Compare after clearing the common ambient-orbit factor, with its p-valuation retained.
            value = evaluate(raw[kind+":"+symbolic["key"](profile(t))],q)
            if (value-factor*out[i]) % (modulus*factor_power):
                raise ArithmeticError((q, target, i, "compressed/labelled mismatch"))
    print(f"q={q}, {family} profile, upper power {power}: {len(targets)} certificate rows, {len(levels[rank])} labelled sources, "
          f"{len(positions)} finite marks checked modulo {modulus}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("q", type=int, nargs="+")
    parser.add_argument("--all-rows", action="store_true")
    parser.add_argument("--rank", type=int, choices=(7, 8), default=7)
    parser.add_argument("--cubic-pin", action="store_true", help="check the additional rank-eight scalar/cubic row")
    args = parser.parse_args()
    if args.cubic_pin and args.rank != 8:
        parser.error("the scalar/cubic certificate is for rank eight")
    for q in args.q:
        if not source["prime_power"](q) or q < 3:
            parser.error("prime powers q >= 3 are required")
        for power in ((2,3) if args.rank==7 else (2,)):
            check(q,power,args.all_rows,args.rank,args.cubic_pin)
