"""Polynomial row reductions over Z[q,1/q] for the two-alphabet core."""

import argparse
from pathlib import Path
from runpy import run_path


class Poly(tuple):
    """Integer coefficients in ascending order; only exact integer quotients are used."""

    def __new__(cls, data=()):
        if isinstance(data, cls):
            return data
        if isinstance(data, int):
            data = (data,)
        data = list(data)
        while data and data[-1] == 0:
            data.pop()
        return tuple.__new__(cls, data)

    def __add__(a, b):
        b = Poly(b)
        result = list(a) + [0]*max(0, len(b)-len(a))
        for k, value in enumerate(b):
            result[k] += value
        return Poly(result)

    __radd__ = __add__

    def __neg__(a):
        return Poly(-v for v in a)

    def __sub__(a, b):
        return a + (-Poly(b))

    def __rsub__(a, b):
        return Poly(b) + (-a)

    def __mul__(a, b):
        b = Poly(b)
        if not a or not b:
            return Poly()
        result = [0]*(len(a)+len(b)-1)
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b):
                    result[i+j] += x*y
        return Poly(result)

    __rmul__ = __mul__

    def __pow__(a, n):
        result = Poly(1)
        for _ in range(n):
            result *= a
        return result

    def divide(a, b):
        if not b:
            raise ZeroDivisionError()
        v = list(a)
        result = [0] * max(0, len(a)-len(b)+1)
        for k in reversed(range(len(result))):
            c, rem = divmod(v[k+len(b)-1], b[-1])
            if rem:
                break
            result[k] = c
            if c:
                for j, value in enumerate(b):
                    v[k+j] -= c*value
        return Poly(result), Poly(v)

    def exact(a, b):
        quotient, rem = a.divide(b)
        if rem:
            raise ArithmeticError((a, b, rem))
        return quotient


Q = Poly((0, 1))


def normalize(row):
    if row:
        power = min(next(i for i, x in enumerate(p) if x) for p in row.values())
        if power:
            return {k: Poly(p[power:]) for k, p in row.items()}
    return row


def subtract(row, scale, pivot):
    result = row.copy()
    for j, p in pivot.items():
        result[j] = result.get(j, Poly()) - scale*p
        if not result[j]:
            del result[j]
    return result


def sparse(rows):
    return [normalize({j: Poly(x) for j, x in enumerate(row) if x}) for row in rows]


def stable_echelon(rows, width):
    """Find a basis by row operations, permitting division of a row by a unit q^a."""
    basis = []
    for k in range(width):
        while True:
            candidates = [i for i, row in enumerate(rows) if k in row]
            if not candidates:
                raise ArithmeticError(("missing stable pivot", k))
            i = min(candidates, key=lambda j: (len(rows[j][k]), abs(rows[j][k][-1]), len(rows[j])))
            pivot = rows.pop(i)
            reduced = []
            leftover = False
            for row in rows:
                if k in row:
                    factor, rem = row[k].divide(pivot[k])
                    if not factor and rem:
                        raise ArithmeticError(("nonintegral stable pivot", k, pivot[k], rem))
                    row = normalize(subtract(row, factor, pivot))
                    leftover |= bool(rem)
                if row:
                    reduced.append(row)
            rows = reduced
            if not leftover:
                basis.append(pivot)
                break
            rows.append(pivot)
    return basis


def coordinates(row, basis):
    result = {}
    for j, pivot in enumerate(basis):
        if j in row:
            c = row[j].exact(pivot[j])
            result[j] = c
            row = subtract(row, c, pivot)
    if row:
        raise ArithmeticError("outside the stable span")
    return result


def unit_index(p):
    return len(p)-1 if abs(p[-1]) == 1 and not any(p[:-1]) else None


def clear_units(rows, columns, on_pivot=None):
    rows = [r for r in rows if r]
    while True:
        options = [(len(row), unit_index(p), i, j) for i, row in enumerate(rows) for j, p in row.items()
                   if unit_index(p) is not None]
        if not options:
            break
        _, k, i, j = min(options)
        pivot = rows.pop(i)
        columns.remove(j)
        if on_pivot is not None:
            on_pivot(j, pivot)
        out = []
        for row in rows:
            if j in row:
                value = row[j]
                if k or pivot[j][-1] < 0:
                    row = {t: p*pivot[j] for t, p in row.items()}
                row = normalize(subtract(row, value, pivot))
            if row:
                out.append(row)
        rows = out
    return rows


def value_at(p, point):
    return sum(p) if point == 1 else sum(p[::2])-sum(p[1::2])


def bezout(a, b):
    x, y, u, v = 1, 0, 0, 1
    while b:
        n, r = divmod(a, b)
        a, b = b, r
        x, u = u, x-n*u
        y, v = v, y-n*v
    return (a, x, y) if a >= 0 else (-a, -x, -y)


def local_units(rows, cols, point):
    # Every pivot has value one or minus one at point, hence is an
    # integral unit at every prime dividing q-point. Bareiss division
    # retains minors of linear combinations of the original rows.
    previous = Poly(1)
    while rows:
        candidates = []
        for j in sorted(cols):
            piv = {}
            d = 0
            for r in sorted(rows, key=lambda a: (len(a.get(j, ())), len(a))):
                val = value_at(r.get(j, ()), point)
                if not val or (d and val % d == 0):
                    continue
                d, a, b = bezout(d, val)
                piv = subtract({i: a*p for i,p in piv.items() if a}, -b, r)
                if d == 1:
                    candidates.append((max(map(len, piv.values())), len(piv), j, piv))
                    break
        if not candidates:
            break
        _, _, j, pivot = min(candidates, key=lambda x:x[:3])
        c = pivot[j]
        cols.remove(j)
        out = []
        for row in rows:
            b = row.get(j, Poly())
            new = {k: v for k in (row.keys() | pivot.keys()) if k != j
                   and (v := (c*row.get(k, Poly()) - b*pivot.get(k, Poly()))) }
            if new:
                out.append({k: v.exact(previous) for k, v in new.items()})
        previous = c
        rows = out
    return rows


def check(rank):
    core = run_path(str(Path(__file__).resolve().parents[1] / "tools" / "fourth-boundary-core.py"))
    stable, boundary = core["matrices"](Q, rank)
    width = len(stable[0])
    basis = stable_echelon(sparse(stable), width)
    columns = set(range(width))
    rows = clear_units([coordinates(r, basis) for r in sparse(boundary)], columns)
    divisors = [Q**2 - 1]
    if rank == 5:
        divisors.append(Q**4 - 1)
    if rank == 6:
        divisors.extend([(Q+1)*(Q**2+1), Q-1])
    expected = {3: [1, 0], 4: [2, 0], 5: [5, 1, 0], 6: [10, 3, 2, 1]}
    for sign in (-1, 1):
        remaining = columns.copy()
        local = local_units(rows, remaining, sign)
        widths = [len(remaining)]
        for divisor in divisors:
            divided = [{k: p.exact(divisor) for k, p in row.items()} for row in local]
            local = local_units(divided, remaining, sign)
            widths.append(len(remaining))
        if widths != expected[rank] or local:
            raise ArithmeticError(("uncertified local presentation", rank, sign, widths))
        print(f"source {rank}, q congruent to {sign}: remaining columns {widths}, final rows zero")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rank", type=int, choices=range(3, 7))
    args = parser.parse_args()
    for rank in ([args.rank] if args.rank else range(3, 7)):
        check(rank)
