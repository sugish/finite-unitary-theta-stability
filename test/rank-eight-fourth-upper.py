"""Check square relations in rank eight with one distinguished scalar."""

import argparse
import gzip
import json
from math import gcd
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def upper_marks(pins, name, shape):
    return [(1,) if name == "x" else (),
            (1,) if name == "v" and shape == (((1,),), ()) else ()]


shared = run_path(str(HERE/"rank-seven-fourth-upper.py"),
                  init_globals={"RANK": 8, "HIGH_MARKS": upper_marks})


def run(rows, p):
    names = list(shared["inventories"](1)[1])
    if set(rows) != set(names):
        raise ArithmeticError("incomplete set of marked orbit sums")
    coefficient = shared["coefficient"]
    fact = shared["scale"]
    values = [shared["row"](1, 2, label, rows[label]) for label in names]
    if p == 0:
        for den, _ in values:
            while gcd(den, 210) > 1:
                den //= gcd(den, 210)
            if den != 1:
                raise ArithmeticError("unexpected generic denominator")
        print("p > 7: 30 unit leading rows.", flush=True)
        return
    vp = shared["linear"]["valuation"]
    depth = vp(fact, p)
    if any(den % p == 0 for den, _ in values):
        raise ArithmeticError("nonunit source denominator")
    for f in range(2 if p == 2 else 1, depth+1):
        q = p**f
        matrix = []
        for den, series in values:
            row = []
            for z in series:
                num = sum(coefficient(z, 2+j)*q**j for j in range(depth//f+1))
                div, rem = divmod(num, p**depth)
                if rem:
                    raise ArithmeticError(("nonintegral normalized projection", p, f))
                row.append(div*pow(den*fact//p**depth, -1, p) % p)
            matrix.append(row)
        shared["linear"]["inverse_mod"](matrix, p)
    print(f"p = {p}: 30 invertible rows at every q >= 3.", flush=True)


def scalar_cubic_marks(pins, name, shape):
    scalar, cubic = shape[0]
    return [(1,) if name == "x" else (),
            (1,) if name == "t" and not scalar and cubic == (1,) and not shape[1] else ()]


cubic = run_path(str(HERE/"rank-seven-fourth-upper.py"), init_globals={
    "RANK": 8, "FIXED_DEGREES": (1, 3), "HIGH_MARKS": scalar_cubic_marks,
    "HIGH_ORDERS": (2, 0)})


def additional(cert, p):
    target = "v:1/-"
    labels = list(cubic["inventories"](2)[1])
    if set(cert) != {target}:
        raise ArithmeticError("incorrect scalar and cubic target")
    den, raw = cubic["row"](2, 2, target, cert[target])
    if p == 0:
        while gcd(den, 210) > 1:
            den //= gcd(den, 210)
        if den != 1:
            raise ArithmeticError("unexpected scalar-cubic denominator")
    else:
        fact = cubic["scale"]
        if den % p == 0:
            raise ArithmeticError(("nonunit scalar-cubic denominator", p, den))
        depth = cubic["linear"]["valuation"](fact, p)
        for f in range(2 if p == 2 else 1, depth+1):
            q = p**f
            for label, series in zip(labels,raw):
                residue = sum(cubic["coefficient"](series, 2+j)*q**j for j in range(depth//f+1))
                expected = int(label==target)*den*fact
                if (residue-expected) % p**(depth+1):
                    raise ArithmeticError(("incorrect scalar-cubic reduction", p, f, label))
    print(f"scalar plus cubic, p={p or '>7'}: normalized additional row verified.", flush=True)


if __name__ == "__main__":
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("primes", type=int, nargs="*", default=[0, 2, 3, 5, 7])
    with gzip.open(HERE/"rank-eight-fourth-upper-one.json.gz", "rt", encoding="ascii") as f:
        data = json.load(f)
    if set(data) != {f"2:{p}" for p in (0, 2, 3, 5, 7)}:
        raise ArithmeticError("incomplete prime coverage")
    with gzip.open(HERE/"rank-eight-fourth-upper-cubic.json.gz", "rt", encoding="ascii") as f:
        extra = json.load(f)
    if set(extra) != set(data):
        raise ArithmeticError("incomplete scalar-cubic prime coverage")
    for prime in args.parse_args().primes:
        run(data[f"2:{prime}"], prime)
        additional(extra[f"2:{prime}"], prime)
