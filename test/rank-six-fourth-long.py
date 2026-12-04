"""Test the simultaneous long scalar projections on true fourth-boundary Hall rows."""

import argparse
from collections import Counter
from functools import cache
from pathlib import Path
from runpy import run_path


root = Path(__file__).resolve().parent.parent
hall = run_path(str(root / "tools" / "third-boundary.py"))
rank5 = run_path(str(root / "tools" / "rank-five-third-recovery.py"))
cert = run_path(str(root / "test" / "rank-five-third.py"))


def check(q):
    degrees = hall["arithmetic"]["orbit_degrees"](q, 8)
    levels = hall["arithmetic"]["class_types"](degrees, 8)
    m, cap, big = q + 1, q**2 - 1, q**4 - 1
    moduli = (q**2, cap * big, q * cap)
    base, scalar = 0, 1
    cubic = degrees.index(3)
    sizes = {t: j for j in range(7) for t in levels[j]}
    pure_ranks = []
    for j in (2, 3):
        smaller = [t for layer in levels[:j] for t in layer]
        rows = []
        for t in levels[j]:
            marks = hall["subgroup_counts"](t, degrees, q)
            rows.append([marks.get(s, 0) for s in smaller])
        _, pivots = cert["echelon"](rows, len(smaller))
        rank = len(levels[j]) - len(pivots)
        expected = m*m-m-1 if j == 2 else len(levels[3])-m*m-m
        if rank != expected:
            raise ArithmeticError(("pure-removal rational dimension", j, rank, expected))
        pure_ranks.append(rank)

    def line_quotients(t, i):
        multiplicities = Counter(k for orbit, k in t if orbit == i)
        longer = 0
        for k, count in sorted(multiplicities.items(), reverse=True):
            quotient = list(t)
            quotient.remove((i, k))
            if k > 1:
                quotient.append((i, k - 1))
            lines = (-q)**longer * (1 - (-q)**count) // m
            yield tuple(sorted(quotient)), lines
            longer += count

    @cache
    def rank5_injection(t):
        weight = sizes[t]
        marks = hall["subgroup_counts"](t, degrees, q)
        # Values on the x,u, scalar and plane rows of the rank-five presentation.
        xsign = int(weight == 2) - int(weight == 5)
        usign = int(weight == 3) - int(weight == 4)
        line_sign = int(weight == 3) - int(weight == 5)
        plane_sign = int(weight == 4) - int(weight == 5)
        b = marks.get(((base, 1),), 0)
        j = marks.get(((base, 2),), 0)
        d = marks.get(((base, 1), (base, 1)), 0)
        n1, n2 = (sum(v for s, v in marks.items() if sizes[s] == k) for k in (1, 2))
        reduced = -line_sign * m * b + plane_sign * m * (j - cap*d)
        tlong = (xsign*q**2 + usign - line_sign * (q**2+1) * n1
                 + plane_sign * ((q**2+1)*n2 - big*(j+m*d)))
        return (usign + reduced, tlong, xsign + reduced)

    @cache
    def rank6_injection(t):
        value = [0, 0, 0]
        for i, sign in ((scalar, 1), (base, -1)):
            for s, count in line_quotients(t, i):
                for a, entry in enumerate(rank5_injection(s)):
                    value[a] += sign * count * entry
        return value

    def column(h):
        total = [0, 0, 0]
        for t, count in hall["subgroup_counts"](h, degrees, q).items():
            if t in sizes:
                for j, entry in enumerate(rank6_injection(t)):
                    total[j] += count * entry
        return tuple(x % d for x, d in zip(total, moduli))

    reps = cert["representatives"](levels[8], degrees, {scalar, base}, 8)
    count = 0
    for h in reps:
        if column(h) != (0, 0, 0):
            raise ArithmeticError(("boundary target", h))
        count += 1
    if column(((cubic, 1),)) != (0, 0, 0):
        raise ArithmeticError("cubic witness for the free coordinate")
    for i in range(m):
        sign = int(i == scalar) - int(i == base)
        if column(tuple(sorted(((cubic, 1), (i, 1))))) != tuple(z % n for z, n in zip((sign, sign, 0), moduli)):
            raise ArithmeticError(("long witness", i))
        if column(((i, 3),)) != tuple(z % n for z, n in zip((0, q*q*sign, sign), moduli)):
            raise ArithmeticError(("short witness", i))

    # Evaluate formula (2) from a different set of rank-five functions: the
    # closed Jordan-block counts, with no general subgroup-polynomial call.
    starts = {d: degrees.index(d) for d in set(degrees)}
    for t in levels[6]:
        total = [0, 0, 0]
        for i, sign in ((scalar, 1), (base, -1)):
            for s, lines in line_quotients(t, i):
                blocks = [(degrees[o], o-starts[degrees[o]], k) for o, k in s]
                marks = rank5["signed_marks"](q, blocks)
                simple, jordan, double, _, _ = marks
                j, d, b = jordan.get(base, 0), double.get(base, 0), simple.get(base, 0)
                u = m*(j-b-cap*d)
                tlong = q*q + (q*q+1)*(sum(sum(row.values()) for row in marks[1:]) - sum(simple.values()))
                tlong -= big*(j+m*d)
                for a, entry in enumerate((u, tlong, 1+u)):
                    total[a] -= sign * lines * entry
        if any((v-w) % n for v, w, n in zip(total, rank6_injection(t), moduli)):
            raise ArithmeticError(("class-value formula", t))
    print(f"q={q}: {len(levels[8])} boundary types ({count} orbits fixing both labels); "
          f"{len(levels[6])} class formulas; scalar witnesses passed modulo {moduli}; "
          f"pure-removal ranks {pure_ranks}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("q", nargs="*", type=int, help="prime powers (default 2 and 3)")
    args = parser.parse_args()
    for q in args.q or (2, 3):
        if not hall["prime_power"](q):
            parser.error("expected prime powers")
        check(q)
