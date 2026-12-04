"""Evaluate the rank-eight mask using finite rectangles and signed Hall counts."""

import argparse
from collections import defaultdict
from functools import cache
from pathlib import Path
from runpy import run_path


root = Path(__file__).resolve().parent.parent
hall = run_path(str(root / "test" / "rank-three-transfer.py"))
injections = hall["local_injections"]
require = hall["shared"]["require"]
marks = run_path(str(root / "tools" / "rank-five-third-recovery.py"))


@cache
def partitions(n, bound=8):
    if n == 0:
        return ((),)
    return tuple((k,) + tail for k in range(1, min(n, bound)+1)
                 for tail in partitions(n-k, k))


def check(q):
    rank, modulus = 8, q**4
    X, m = -q, q+1
    # Thirty-two blocks suffice: 32 minus the centralizer valuation bound
    # 8*7/2 is four in powers of q.
    rectangle = 32
    one = (1,) + (0,)*rank

    def multiply(a, b):
        return tuple(sum(a[j]*b[k-j] for j in range(k+1)) % modulus for k in range(rank+1))

    def power(a, n):
        v = one
        while n:
            if n % 2:
                v = multiply(v, a)
            n //= 2
            a = multiply(a, a)
        return v

    def inverse(a):
        require(a[0] == 1, "local series has nonunit constant term")
        v = [1]
        for k in range(1, rank+1):
            v.append(-sum(a[j]*v[k-j] for j in range(1, k+1)) % modulus)
        return tuple(v)

    @cache
    def subgroup(s, t, parameter):
        a, r = divmod(injections(t, s, parameter), injections(t, t, parameter))
        if r:
            raise ArithmeticError("nonintegral signed Hall count")
        return a

    @cache
    def local(degree, blocks, mark=()):
        # Every ambient block has length eight, including the scalar
        # blocks appended by the quadratic polynomial in the mask.
        group, parameter = (rank,)*blocks, X**degree
        v = [0]*(rank+1)
        for n in range(rank//degree+1):
            v[n*degree] = sum(subgroup(group, t, parameter)*subgroup(t, mark, parameter)
                              for t in partitions(n)) % modulus
        return tuple(v)

    counts = marks["orbit_inventory"](q, rank)
    require(counts[3] >= 1, "missing cubic orbit")
    unmarked = one
    for degree, num_orbits in counts.items():
        unmarked = multiply(unmarked, power(local(degree, rectangle), num_orbits-int(degree in (1, 3))))

    # Distinguish scalar 0 and one cubic orbit. Each other orbit of the
    # same degree has an identical rectangle and local subgroup series.
    raw = defaultdict(int)
    for omit_scalar in (0, 1):
        for omit_cubic in (0, 1):
            sign = (-1)**(omit_scalar+omit_cubic)
            cubic = local(3, rectangle*(1-omit_cubic))
            for j, h in enumerate((X**7, -X**2-X**5, 1)):
                first = rectangle*(1-omit_scalar)+j
                F = multiply(unmarked, multiply(cubic, local(1, first)))
                c = sign*h
                raw["x"] += c*(F[5]-F[8])
                raw["u"] += c*(F[6]-F[7])

                def marked(degree, blocks, mark):
                    return multiply(local(degree, blocks, mark), inverse(local(degree, blocks)))

                line = []
                for i in range(m):
                    n = first if i == 0 else rectangle
                    line.append(marked(1, n, (1,)))
                    for key, mark, weight in (("y", (1,), 6), ("J", (2,), 7), ("D", (1, 1), 7)):
                        g = multiply(F, marked(1, n, mark))
                        raw[key, i] += c*(g[weight]-g[8])
                    for k in range(i):
                        g = multiply(F, multiply(line[k], line[i]))
                        raw[k, i] += c*(g[7]-g[8])
                if counts[2]:
                    g = multiply(F, marked(2, rectangle, (1,)))
                    raw["H"] += c*(g[7]-g[8])

    s = [raw["y", i] + q*m*raw["D", i] for i in range(m)]
    jordan = [raw["J", i] + m*raw["D", i] for i in range(m)]
    planes = jordan + [raw[i, j] + q*(raw["D", i]+raw["D", j])
                       for j in range(m) for i in range(j)]
    if counts[2]:
        planes.append(raw["H"])
    weak = [raw["u"] + m*(jordan[0]-s[0])] + [v-s[0] for v in s[1:]]
    require(all(v % q == 0 for v in weak), "some scalar coordinate survives")
    require(all((v-jordan[0]) % q**2 == 0 for v in planes), "some two-box coordinate survives")
    common = (raw["x"]-raw["u"]) % q**3
    if common != q**2:
        raise ArithmeticError(("unexpected common coefficient", q, common))
    print(f"q={q}: common coefficient {common} modulo {q**3}, "
          "all scalar and two-box coordinates vanish at their moduli")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fields", nargs="*", type=int, help="field sizes (default 2,3,4,5,8,9)")
    args = parser.parse_args()
    for field in args.fields or (2, 3, 4, 5, 8, 9):
        if not marks["prime_power"](field):
            parser.error("q must be a prime power")
        check(field)
