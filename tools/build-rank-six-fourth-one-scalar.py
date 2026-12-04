"""Regenerate the 29 single-scalar source relations in each defining-characteristic case.

Default: regenerate the four cases and compare the decoded result with the published JSON.
Use --case 2, for example, to reproduce only the certificate for q=2^f with f>=2.
An optional --output writes the regenerated cases as gzip-compressed JSON.
"""

import argparse
from fractions import Fraction
import gzip
import json
from math import lcm
from pathlib import Path
from runpy import run_path


test_dir = Path(__file__).resolve().parents[1] / "test"
published = test_dir / "rank-six-fourth-one-scalar.json.gz"
hall = run_path(str(test_dir / "rank-six-fourth-one-scalar.py"))
multiply = hall["mul"]
lower = list(hall["lower"].items())
marks = list(hall["marked"].items())
leading_degree = 2


def accumulate(row, key, value):
    if value:
        value += row.get(key, 0)
        if value:
            row[key] = value
        else:
            del row[key]


def add_multiple(row, vector, scalar):
    for key, value in vector.items():
        accumulate(row, key, value*scalar)


def local_valuation(value, p):
    num, den = abs(value.numerator), value.denominator
    power = 0
    while num % p == 0:
        power += 1
        num //= p
    while den % p == 0:
        power -= 1
        den //= p
    return power


def transfer_coefficients(limit):
    """Laurent coefficients for the top-source relations and their marked projections."""
    entries = [[{} for _ in lower] for _ in marks]
    poles = [0]*len(lower)
    sources = []
    scaling = hall["scaling"]
    for top in hall["sources"]:
        top_power, top_unit = hall["aut"](top)
        inverse = hall["hall"]["inverse"](top_unit)
        ambient = [(i,hall["count"](top,t,True)) for i,(_, (kind,t)) in enumerate(marks)
                   if hall["pairs"][kind][1] == 6]
        coefficients = {}
        for k, (_, (j, smaller)) in enumerate(lower):
            count = hall["count"](top, smaller, False)
            if not count:
                continue
            lower_power, lower_unit = hall["aut"](smaller)
            shift = lower_power-top_power
            sign = (-1)**(j+1)
            numerator = tuple(sign*v for v in multiply(multiply(lower_unit, inverse), count))
            coefficients[k] = shift, numerator
            poles[k] = max(poles[k], -shift)
            for i, mark_sum in ambient:
                product = multiply(numerator, mark_sum)
                for degree, value in enumerate(product[:max(0, limit-shift+1)]):
                    accumulate(entries[i][k], shift+degree, -Fraction(value, scaling))
        sources.append(coefficients)
    for i, (_, (kind, mark)) in enumerate(marks):
        low, high = hall["pairs"][kind]
        for k, (_, (j, smaller)) in enumerate(lower):
            sign = int(j == low)-int(j == high)
            if sign:
                for degree, value in enumerate(hall["count"](smaller, mark, True)):
                    accumulate(entries[i][k], degree, Fraction(sign*value, scaling))
        high_poly = hall["high"](mark) if kind == "t" else ()
        entries[i].append({leading_degree+d: value for d,value in enumerate(high_poly) if value})
    return sources, entries, poles+[0]


def solve_case(p, system):
    min_degree = 2 if p == 2 else 1
    guard = local_valuation(hall["scaling"], p)//min_degree if p else 0
    limit = leading_degree+guard
    sources, entries, poles = system
    # Unknowns are the coefficients of each lower input and the allowed high correction.
    variables = [(k,d) for k,pole in enumerate(poles) for d in range(limit+pole+1)]
    index = {item:i for i,item in enumerate(variables)}
    next_slack = len(variables)
    pivots = {}

    def insert(row):
        for i, base in pivots.items():
            if i in row:
                add_multiple(row, base, -row[i])
        free = [j for j in row if j >= 0]
        if free:
            pivot = min(free, key=lambda j: (local_valuation(row[j],p),j)) if p else min(free)
            inverse = Fraction(1, row[pivot])
            pivots[pivot] = {j:value*inverse for j,value in row.items()}
        elif row:
            raise ArithmeticError("inconsistent coefficient equations")

    # First cancel every negative Laurent power of each individual top coefficient.
    for coefficients in sources:
        equations = {}
        for k,(shift,poly) in coefficients.items():
            for d in range(max(0,-shift)):
                for j,value in enumerate(poly[:-shift-d]):
                    accumulate(equations.setdefault(shift+d+j,{}), index[k,d], value)
        for degree in sorted(equations):
            insert(equations[degree])

    # The degree-two coefficient matrix is the identity. Higher coefficients are
    # allowed the precise slack from q=p^f so its specialization stays invertible.
    for i, row in enumerate(entries):
        equations = {}
        for k, poly in enumerate(row):
            for j, value in poly.items():
                for d in range(min(limit-j,limit+poles[k])+1):
                    accumulate(equations.setdefault(j+d,{}), index[k,d], value)
        for degree in sorted(equations):
            equation = equations[degree]
            if degree > leading_degree and p:
                equation[next_slack] = Fraction(1, p**(min_degree*(degree-leading_degree)-1))
                next_slack += 1
            if degree == leading_degree:
                equation[-i-1] = -1  # all 29 right-hand sides simultaneously
            insert(equation)

    solutions = {}
    for pivot,row in reversed(pivots.items()):
        result = {}
        for col,value in row.items():
            if col < 0:
                accumulate(result, -col-1, -value)
            elif col in solutions:
                add_multiple(result, solutions[col], -value)
        if result:
            solutions[pivot] = result

    output = {}
    for i,(target, _) in enumerate(marks):
        values = [(variables[col], row[i]) for col,row in solutions.items() if col < len(variables) and i in row]
        denominator = lcm(*(v.denominator for _,v in values))
        inputs = {}
        for (k,degree),value in values:
            label = lower[k][0] if k < len(lower) else "high"
            poly = inputs.setdefault(label, [])
            poly.extend([0]*(degree+1-len(poly)))
            poly[degree] = int(denominator*value)
        output[target] = {"denominator":denominator, "inputs":inputs}
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=("generic","2","3","5"), action="append",
                        help="restrict regeneration to one or more characteristic cases")
    parser.add_argument("--output", type=Path, help="write a gzip JSON file with the regenerated cases")
    args = parser.parse_args()
    cases = args.case or ["generic","2","3","5"]
    primes = [0 if case == "generic" else int(case) for case in cases]
    limit = leading_degree+max((local_valuation(hall["scaling"],p)//(2 if p == 2 else 1) if p else 0)
                               for p in primes)
    system = transfer_coefficients(limit)
    generated = {}
    for case,p in zip(cases,primes):
        generated[case] = solve_case(p, system)
        print(f"{case}: regenerated {len(generated[case])} certificate rows", flush=True)
    with gzip.open(published, "rt", encoding="ascii") as stream:
        expected = json.load(stream)
    for case,results in generated.items():
        if results != expected[case]:
            different = [target for target in results if results[target] != expected[case].get(target)]
            raise ArithmeticError((case, "published rows differ", different))
    print("All regenerated rows equal the decoded published certificate.")
    if args.output:
        if len(generated) != len(expected) and args.output.resolve() == published:
            parser.error("choose a separate output file for a subset of the four cases")
        payload = json.dumps(generated, sort_keys=True, separators=(",", ":")).encode("ascii")
        args.output.write_bytes(gzip.compress(payload, mtime=0))


if __name__ == "__main__":
    main()
