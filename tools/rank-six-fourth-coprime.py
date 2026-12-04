"""Prime-to-characteristic fourth-boundary recovery in source ranks six through eight."""

import argparse
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations
from math import gcd, lcm
from pathlib import Path
from runpy import run_path


here = Path(__file__).resolve().parent
core = run_path(str(here / "fourth-boundary-core.py"))
fourth = run_path(str(here / "fourth-boundary.py"))
labels = fourth["labels"]
hall = fourth["third"]
smith = run_path(str(here.parent / "test" / "rank-five-third.py"))
parts = core["partitions"]
one = {(): 1}


def add(out, poly, scale=1):
    for key, value in poly.items():
        updated = out.get(key, 0) + scale*value
        if updated:
            out[key] = updated
        else:
            out.pop(key, None)


def multiply(a, b):
    """Factors (0,0,j), (0,1,j) are B_j,H_j. Others are invariant orbit factors."""
    out = {}
    for mu, x in a.items():
        for nu, y in b.items():
            key = tuple(sorted(mu+nu))
            if sum(d*j for d, _, j in key) <= 3:
                out[key] = out.get(key, 0) + x*y
    return {k: v for k, v in out.items() if v}


def series_product(a, b, bound):
    out = [{} for _ in range(bound+1)]
    for i, p in enumerate(a):
        for j, z in enumerate(b[:bound-i+1]):
            add(out[i+j], multiply(p, z))
    return out


def inverse_series(a):
    out = [one]
    for j in range(1, len(a)):
        z = {}
        for k in range(1, j+1):
            add(z, multiply(a[k], out[j-k]), -1)
        out.append(z)
    return out


def power_series(a, exponent):
    bound = len(a)-1
    result = [one] + [{} for _ in range(bound)]
    while exponent:
        if exponent % 2:
            result = series_product(result, a, bound)
        exponent //= 2
        if exponent:
            a = series_product(a, a, bound)
    return result


@cache
def elementary_monomial(mu, alpha):
    """Coefficient of m_alpha in the elementary product e_mu (0-1 matrices)."""
    if not mu:
        return int(not any(alpha))
    total = 0
    for indices in combinations([i for i, a in enumerate(alpha) if a], mu[0]):
        reduced = list(alpha)
        for i in indices:
            reduced[i] -= 1
        total += elementary_monomial(mu[1:], tuple(sorted(reduced, reverse=True)))
    return total


@cache
def elementary_h(n):
    if n == 0:
        return one
    out = {}
    for j in range(1, n+1):
        for key, v in elementary_h(n-j).items():
            k = tuple(sorted(key + (j,)))
            out[k] = out.get(k, 0) + (-1)**(j-1)*v
    return {k: v for k, v in out.items() if v}


@cache
def elementary_product_h(mu):
    out = one
    for j in mu:
        z = {}
        for key, x in out.items():
            for term, y in elementary_h(j).items():
                t = tuple(sorted(key+term))
                z[t] = z.get(t, 0) + x*y
        out = z
    return out


def monomials_to_h(n, values):
    # e_(lambda transpose) has leading monomial m_lambda with coefficient 1.
    shapes = sorted(parts(n), reverse=True)
    remainder = dict(values)
    result = {}
    for i, lam in enumerate(shapes):
        v = remainder.get(lam, 0)
        if v:
            mu = tuple(sum(a >= k for a in lam) for k in range(1, lam[0]+1))
            if elementary_monomial(mu, lam) != 1:
                raise ArithmeticError("nonunit elementary transition")
            add(result, elementary_product_h(mu), v)
            for alpha in shapes[i:]:
                remainder[alpha] = remainder.get(alpha, 0) - v*elementary_monomial(mu, alpha)
    if any(remainder.values()):
        raise ArithmeticError("monomial coefficients remain")
    return result


@cache
def local_subtypes(x, lam):
    result = []
    for tau in hall["subpartitions"](lam):
        a = hall["local_injections"](tau, lam, x)
        c = hall["local_injections"](tau, tau, x)
        value, remainder = divmod(a, c)
        if remainder:
            raise ArithmeticError("nonintegral local subgroup count")
        if value:
            result.append((tau, value))
    return result


@cache
def flags(x, lam, alpha):
    if len(alpha) <= 1:
        return 1
    size = sum(alpha[1:])
    return sum(v*flags(x, tau, alpha[1:]) for tau, v in local_subtypes(x, lam)
               if sum(tau) == size)


@cache
def class_h(x, lam):
    size = sum(lam)
    return monomials_to_h(size, {alpha: flags(x, lam, alpha) for alpha in parts(size)})


@cache
def adams_h(d, j):
    if not j:
        return one
    raw = monomials_to_h(d*j, {tuple(d*i for i in alpha): 1 for alpha in parts(j)})
    return {tuple((0, 0, k) for k in lam): v for lam, v in raw.items()}


def choose_scalars(q, terms):
    freq = Counter(i for n, t in terms if n for d, i, _ in t if d == 1)
    used = set(freq)
    i = 0
    while len(freq)-len(used) < 2 and i < q+1:
        if i not in used:
            freq[i] = 0
        i += 1
    # The eliminated scalar is the least frequent, preferably absent.
    c, b = sorted(freq, key=lambda i: (freq[i], i))[:2]
    return b, c


class Alphabet:
    def __init__(self, q, terms, base, eliminated, rank=6):
        self.q, self.base, self.eliminated = q, base, eliminated
        self.rank = rank
        self.counts = labels["orbit_inventory"](q, rank)
        self.active = {(d,i) for n, t in terms if n for d,i,_ in t}
        self.special = None

    def eliminated_series(self):
        # Recover the removed scalar alphabet from the product of all orbit alphabets.
        rank = self.rank
        mass = [one] + [{((0,1,j),): 1} for j in range(1, rank+1)]
        result = [one]
        for j in range(1, rank+1):
            value = {((0,1,j),): (-self.q)**j-1}
            for k in range(1, j):
                add(value, multiply(result[k], mass[j-k]), -1)
            result.append(value)
        for d, count in self.counts.items():
            # All scalar alphabets except the eliminated one contribute B.
            exponent = count - int(d == 1)
            s = [adams_h(d,j//d) if j%d == 0 else {} for j in range(rank+1)]
            result = series_product(result, power_series(inverse_series(s), exponent), rank)
            if d > 3:
                continue
            used = {i for e,i in self.active if e == d}
            distinguished = {self.base, self.eliminated} if d == 1 else set()
            # Every monomial of invariant weight <=3 can involve at most 3//d
            # unused labels. Killing the other labels preserves each orbit of
            # coefficients under permutations of the unused labels.
            available = sorted(used-distinguished)
            occupied = used | distinguished
            unseen = (i for i in range(count) if i not in occupied)
            available.extend(i for _,i in zip(range(3//d), unseen))
            for i in available:
                s = [one] + [{((d,i,j//d),): 1} if j%d == 0 and j <= 3 else {}
                             for j in range(1, rank+1)]
                result = series_product(result, inverse_series(s), rank)
        return result

    def generator(self, d, i, j):
        if (d,i) == (1, self.base):
            return {((0,0,j),): 1}
        if (d,i) == (1, self.eliminated):
            if self.special is None:
                self.special = self.eliminated_series()
            return self.special[j]
        out = adams_h(d,j).copy()
        for k in range(1, min(j, 3//d)+1):
            add(out, multiply({((d,i,k),): 1}, adams_h(d,j-k)))
        return out

    def expand(self, blocks):
        by_orbit = defaultdict(list)
        for d,i,k in blocks:
            by_orbit[d,i].append(k)
        result = one
        for (d,i), lengths in by_orbit.items():
            value = {}
            for mu, coefficient in class_h((-self.q)**d, tuple(sorted(lengths))).items():
                term = one
                for j in mu:
                    term = multiply(term, self.generator(d,i,j))
                add(value, term, coefficient)
            result = multiply(result, value)
        return result


@cache
def core_order_map(q, rank, gap=2):
    stable, boundary = core["matrices"](q, rank, gap)
    width = len(stable[0])
    basis, _ = smith["echelon"](stable, width)
    coords = smith["arith"]["coordinates"]
    rows = [coords(row, basis) for row in boundary]
    if any(v is None for v in rows):
        raise ArithmeticError("boundary outside stable core")
    relations, pivots = smith["echelon"](rows, width)
    factors, image, _ = smith["quotient"](relations, pivots, width)

    def order(poly):
        v = coords([poly.get(t, 0) for t in core["types"](rank)], basis)
        if v is None:
            raise ArithmeticError("indicator outside stable core")
        k = smith["order_of_image"](image(v), factors)
        if k is None:
            raise ArithmeticError("unexpected free component in the free kernel")
        common = gcd(k, q)
        while common > 1:
            k //= common
            common = gcd(k, q)
        return k

    return order


def recovery(q, terms, choices=None, rank=6):
    """Return (free coordinate, prime-to-q least multiplier), with None at nonzero free value."""
    terms = list(terms)
    if rank not in (6, 7, 8):
        raise ValueError("source rank must be six, seven or eight")
    free = sum(n*fourth["free_coordinate"](q,t) for n,t in terms if n) if rank == 6 else 0
    if free or not any(n for n,_ in terms):
        return free, None if free else 1
    b,c = choices or choose_scalars(q, terms)
    alphabet = Alphabet(q, terms, b, c, rank)
    total = {}
    for n,t in terms:
        if n:
            add(total, alphabet.expand(t), n)
    coeffs = defaultdict(dict)
    for monomial, v in total.items():
        inv = tuple(t for t in monomial if t[0])
        core_key = tuple(sorted(-k if i else k for d,i,k in monomial if not d))
        coeffs[inv][core_key] = v
    orders = []
    for inv, poly in coeffs.items():
        core_rank = rank - sum(d*k for d,_,k in inv)
        orders.append(core_order_map(q, core_rank, rank-4)(poly))
    return 0, lcm(*orders)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("q", type=int)
    parser.add_argument("--rank", type=int, choices=(6, 7, 8), default=6)
    parser.add_argument("--term", nargs=2, action="append", default=[], metavar=("COEFFICIENT", "CLASS"))
    args = parser.parse_args()
    if not hall["prime_power"](args.q):
        parser.error("q must be a prime power")
    try:
        inv = labels["orbit_inventory"](args.q, args.rank)
        terms = [(int(a), labels["parse_class"](t, inv)) for a,t in args.term]
        free, order = recovery(args.q, terms, rank=args.rank)
    except ValueError as exc:
        parser.error(str(exc))
    print(f"free coordinate {free}; positive multiplier exists: {not free}")
    if order is not None:
        print(f"part of least uniform multiplier coprime to q: {order}")
