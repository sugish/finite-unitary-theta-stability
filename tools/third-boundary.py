"""Compute third-boundary invariant factors and recovery using source types only."""

import argparse
from collections import Counter, defaultdict
from functools import cache
from itertools import chain, product
from math import gcd, lcm, prod
from pathlib import Path
from runpy import run_path


root = Path(__file__).resolve().parent.parent
hall = run_path(str(root / "test" / "rank-three-transfer.py"))
arithmetic = hall["shared"]
local_injections = hall["local_injections"]
prime_power = run_path(str(root / "tools" / "second-boundary-recovery.py"))["prime_power"]


@cache
def subpartitions(parts):
    """All partitions contained in the diagram, encoded in increasing order."""
    result = {()}
    for cap in sorted(parts, reverse=True):
        result |= {p + (j,) for p in result if len(p) < len(parts)
                   for j in range(1, min(cap, p[-1] if p else cap) + 1)}
    return tuple(tuple(reversed(p)) for p in sorted(result))


def subgroup_counts(source, degrees, q):
    """Sparse Hall row B[source, subtype], including the empty and full types."""
    blocks = defaultdict(list)
    for label, length in source:
        blocks[label].append(length)
    choices = []
    for label, lengths in blocks.items():
        parts = tuple(lengths)
        x = (-q)**degrees[label]
        local = []
        for sub in subpartitions(parts):
            n = local_injections(sub, parts, x)
            count, remainder = divmod(n, local_injections(sub, sub, x))
            if remainder:
                raise ArithmeticError("nonintegral subgroup count")
            local.append((tuple((label, k) for k in sub), count))
        choices.append(local)
    return {tuple(chain.from_iterable(t for t, _ in assignment)): prod(b for _, b in assignment)
            for assignment in product(*choices)}


def mark_row(weight, rank, counts, marks):
    result = [0] * (2 + len(marks))
    if weight in (rank - 3, rank):
        result[0] = 1 if weight == rank - 3 else -1
    if weight in (rank - 2, rank - 1):
        result[1] = 1 if weight == rank - 2 else -1
    for i, (size, mu) in enumerate(marks, 2):
        if weight in (rank - 3 + size, rank):
            result[i] = counts.get(mu, 0) * (-1 if weight == rank else 1)
    return result


def source_data(q, rank, mark_sizes=(1, 2), row_function=mark_row):
    degrees = arithmetic["orbit_degrees"](q, rank)
    levels = arithmetic["class_types"](degrees, rank)
    marks = [(size, t) for size in mark_sizes for t in levels[size]]
    lower = [(j, t) for j in range(rank) for t in levels[j]]
    index = {t: i for i, (_, t) in enumerate(lower)}
    aut = [(-1)**j * arithmetic["centralizer"](q, degrees, t) for j, t in lower]
    group_order = q**(rank*(rank-1)//2) * prod(q**j - (-1)**j for j in range(1, rank+1))
    relations = []
    for j, t in lower:
        row = row_function(j, rank, subgroup_counts(t, degrees, q), marks)
        relations.append([group_order*x for x in row])
    constraints, indicators = [], []
    for source in levels[rank]:
        counts = subgroup_counts(source, degrees, q)
        centralizer = arithmetic["centralizer"](q, degrees, source)
        indicator = [(-1)**rank * x for x in row_function(rank, rank, counts, marks)]
        indicators.append(indicator)
        nonzero = [(j, v) for j, v in enumerate(indicator) if v]
        coeff = {}
        for t, count in counts.items():
            if t == source:
                continue
            i = index[t]
            coeff[i] = count * aut[i]
            multiple = (group_order // centralizer) * coeff[i]
            for j, value in nonzero:
                relations[i][j] -= multiple * value
        constraints.append((centralizer, coeff))
    return group_order, constraints, relations, indicators, levels[rank]


def primary_part(n, p):
    power = 1
    while n % p == 0:
        power *= p
        n //= p
    return power


def constraint_kernel(constraints, size, p, period):
    """Intersect the source congruences in (Z/period)^size, retaining generators."""
    rows = [{i: 1} for i in range(size)]
    columns = [{i: 1} for i in range(size)]

    def set_entry(j, i, value):
        if value:
            rows[j][i] = columns[i][j] = value
        else:
            rows[j].pop(i, None)
            columns[i].pop(j, None)

    for centralizer, coeff in constraints:
        modulus = primary_part(centralizer, p)
        if modulus == 1:
            continue
        values = defaultdict(int)
        for i, entry in coeff.items():
            if entry % modulus:
                for j, v in columns[i].items():
                    values[j] += entry*v
        active = {j: v % modulus for j, v in values.items() if v % modulus}
        if not active:
            continue
        pivot = min(active, key=lambda j: (gcd(modulus, active[j]), len(rows[j])))
        value = active.pop(pivot)
        common = gcd(value, modulus)
        step = modulus // common
        inverse = pow(value // common, -1, step)
        pivot_entries = list(rows[pivot].items())
        for j, v in active.items():
            factor = (-(v // common)*inverse) % step
            for i, entry in pivot_entries:
                set_entry(j, i, (rows[j].get(i, 0) + factor*entry) % period)
        for i, entry in pivot_entries:
            set_entry(pivot, i, entry*step % period)
    return rows


def local_relations(constraints, relations, p, period):
    generators = constraint_kernel(constraints, len(relations), p, period)
    result = list(relations)  # period times each original coefficient vector
    for g in generators:
        if not g:
            continue
        row = [0] * len(relations[0])
        for i, coefficient in g.items():
            row = [x + coefficient*y for x, y in zip(row, relations[i])]
        if any(x % period for x in row):
            raise ArithmeticError("unsatisfied source divisibility")
        result.append([x // period for x in row])
    return result


def local_diagonal(rows, modulus, width):
    """Return p-power Smith pivots and column operations, or request more precision."""
    mat = [[v % modulus for v in row] for row in rows]
    changes = []
    for i in range(width):
        best = modulus
        for j in range(i, len(mat)):
            for k in range(i, width):
                val = gcd(modulus, mat[j][k])
                if val < best:
                    best, pivot_row, pivot_col = val, j, k
                    if best == 1:
                        break
            if best == 1:
                break
        if best == modulus:
            return None
        mat[i], mat[pivot_row] = mat[pivot_row], mat[i]
        if pivot_col != i:
            for row in mat:
                row[i], row[pivot_col] = row[pivot_col], row[i]
        pivot = mat[i]
        unit_inverse = pow(pivot[i] // best, -1, modulus)
        tail = [v*unit_inverse % modulus for v in pivot[i+1:]]
        changes.append((best, pivot_col, [v // best for v in tail]))
        for row in mat[i+1:]:
            if row[i]:
                multiple = row[i] // best
                row[i+1:] = [(v-multiple*t) % modulus for v, t in zip(row[i+1:], tail)]
                row[i] = 0
    return changes


def finite_recovery(q, rank, data):
    """Reduce a full-rank relation lattice with torsion supported on primes of |U_r|."""
    group_order, constraints, relations, indicators, sources = data
    width = len(relations[0])
    factors, reductions = [1] * width, []
    primes = {p for j in range(1, rank+1)
              for p in arithmetic["prime_divisors"](q**j - (-1)**j)}
    primes.update(arithmetic["prime_divisors"](q))
    for p in sorted(primes):
        period = primary_part(group_order, p)
        rows = local_relations(constraints, relations, p, period)
        modulus = p
        changes = local_diagonal(rows, modulus, width)
        while changes is None:
            modulus *= modulus
            changes = local_diagonal(rows, modulus, width)
        for i, (power, _, _) in enumerate(changes):
            factors[i] *= power
        reductions.append((modulus, changes))

    def multiplier(terms):
        target = [0] * width
        for coefficient, class_id in terms:
            if not 0 <= class_id < len(sources):
                raise ValueError(f"class ID {class_id} is outside 0..{len(sources)-1}")
            target = [x + coefficient*y for x, y in zip(target, indicators[class_id])]
        order = 1
        for modulus, changes in reductions:
            coords, local_order = list(target), 1
            for i, (power, pivot, tail) in enumerate(changes):
                coords[pivot], coords[i] = coords[i], coords[pivot]
                local_order = lcm(local_order, power // gcd(power, coords[i]))
                coords[i+1:] = [(v-coords[i]*t) % modulus for v, t in zip(coords[i+1:], tail)]
            order *= local_order
        return order

    return [v for v in factors if v != 1], sources, multiplier


def recovery_data(q, rank):
    """Reduce the source presentation once, including transformations of class values."""
    return finite_recovery(q, rank, source_data(q, rank))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("q", type=int, help="prime power")
    parser.add_argument("--rank", type=int, default=5, help="source rank, at least five")
    parser.add_argument("--term", action="append", type=int, nargs=2, default=[],
                        metavar=("COEFFICIENT", "CLASS_ID"))
    parser.add_argument("--classes", action="store_true",
                        help="list every source ID, inverse orbit/block label and least multiplier")
    args = parser.parse_args()
    if not prime_power(args.q) or args.rank < 5:
        parser.error("q must be a prime power and rank must be at least five")
    try:
        factors, sources, multiplier = recovery_data(args.q, args.rank)
        order = multiplier(args.term)
    except ValueError as exc:
        parser.error(str(exc))
    print(f"U_{args.rank}({args.q}): {len(sources)} source classes; "
          f"invariant factor multiplicities {dict(Counter(factors))}")
    if args.term:
        print(f"least uniform multiplier = {order}; integrally recoverable = {order == 1}")
    if args.classes:
        for i, t in enumerate(sources):
            print(f"{i} {t}  least multiplier {multiplier([(1, i)])}")
