"""Order in the first two defining-characteristic layers of the lift U_7(q) to U_10(q)."""

from collections import Counter
from functools import cache
from math import gcd, lcm
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
old = run_path(str(HERE / "rank-six-fourth-local-tests.py"))
third = old["third"]
arithmetic = third["arithmetic"]
rank_five = old["rank_five"]
rank_seven_third = old["rank_six"]
echelon = run_path(str(HERE.parent / "test" / "rank-five-third.py"))["echelon"]


@cache
def centralizer(q, blocks):
    orbits = sorted({(d,i) for d,i,k in blocks})
    ranks = [d for d,i in orbits]
    positions = {label:i for i,label in enumerate(orbits)}
    shape = tuple(sorted((positions[d,i], k) for d,i,k in blocks))
    return arithmetic["centralizer"](q, ranks, shape)


def restricted_mean(q, shape, size):
    if (1, 0, 7-size) not in shape:
        return 0
    rest = list(shape)
    rest.remove((1, 0, 7-size))
    numerator = centralizer(q, shape)
    value, rem = divmod(numerator, centralizer(q, tuple(rest)))
    if rem:
        raise ArithmeticError("nonintegral restricted-mean class value")
    return value


def representative_alphabet(q, prime, used):
    """One label per absent nonscalar degree, up to three per prime-to-p scalar batch."""
    inventory = rank_five["orbit_inventory"](q, 3)
    labels = []
    groups = {}
    for d in (1, 2, 3):
        active = sorted(i for deg,i in used if deg == d)
        for i in active:
            groups[d,i] = len(labels)
            labels.append((d,i))
        missing = (i for i in range(inventory[d]) if (d,i) not in used)
        if d > 1:
            i = next(missing, None)
            if i is not None:
                groups[d,i] = len(labels)
                labels.append((d,i))
            continue
        # S_b has p-prime order for b<p. Types through degree three
        # use at most three labels from one batch.
        group = None
        for j,i in enumerate(missing):
            slot = j % (prime-1)
            if slot == 0:
                group = len(labels)
            if slot < 3:
                groups[d,i] = group
                labels.append((d,i))
    return labels, groups


def pure_triple_order(q, prime, counts, used, compress=True):
    triples = {shape:v for shape,v in counts.items() if v and sum(d*k for d,i,k in shape)==3}
    upper = q*q // gcd(q*q, *triples.values())
    if upper == 1:
        return 1
    if compress:
        # e_P-e_R is a pure cubic array. A missing cubic contributes zero.
        cubic = [v for t,v in triples.items() if len(t)==1 and t[0][0]==3]
        if len(cubic) < (q**3-q)//3:
            cubic.append(0)
        if cubic and q*q//gcd(q*q, *(v-cubic[0] for v in cubic)) == upper:
            return upper
    if compress:
        labels,groups = representative_alphabet(q, prime, used)
    else:
        sizes = rank_five["orbit_inventory"](q,3)
        labels = [(d,i) for d,count in sizes.items() for i in range(count)]
        groups = {label:i for i,label in enumerate(labels)}

    degrees = [d for d,i in labels]
    levels = arithmetic["class_types"](degrees,3)
    group_order = q**3*(q+1)*(q*q-1)*(q**3+1)

    @cache
    def orbit_key(t):
        local = {}
        for i,k in t:
            local.setdefault(i,[]).append(k)
        return tuple(sorted((degrees[i],groups[labels[i]],tuple(sorted(parts)))
                            for i,parts in local.items()))

    # The last coordinate is the pairing with the given triple-mark vector.
    index = {key:i for i,key in enumerate(dict.fromkeys(
        orbit_key(t) for layer in levels[:3] for t in layer))}
    seen = set()
    rows = []
    for t in levels[3]:
        key = orbit_key(t)
        if key in seen:
            continue
        seen.add(key)
        c = arithmetic["centralizer"](q, degrees, t)
        row = [0]*(len(index)+1)
        for sub,n in third["subgroup_counts"](t, degrees, q).items():
            if sub != t:
                row[index[orbit_key(sub)]] += (group_order//c)*n
        actual = tuple(sorted((*labels[i],k) for i,k in t))
        row[-1] = triples.get(actual,0)
        rows.append(row)
    reduced, pivots = echelon(rows, len(index)+1)
    divisor = reduced[-1][-1] if pivots and pivots[-1]==len(index) else 0
    return q*q // gcd(q*q, divisor)


def lower_orders(q, terms):
    """Return orders in the short and square tests on a signed class combination."""
    if not third["prime_power"](q):
        raise ValueError("a prime power is required")
    total = Counter()
    for n,shape in terms:
        total[tuple(sorted(shape))] += n
    terms = [(n,shape) for shape,n in total.items() if n]
    if not terms:
        return 1,1
    p = next(arithmetic["prime_divisors"](q))
    short_value = sum(n*(restricted_mean(q,t,4)-restricted_mean(q,t,3)-
                         restricted_mean(q,t,6)+restricted_mean(q,t,5)) for n,t in terms)
    short = q // gcd(q, short_value)
    counts = Counter()
    for n,shape in terms:
        for sub,value in old["submarks"](q,shape).items():
            counts[sub] += n*value
    used = {(d,i) for n,t in terms for d,i,k in t if d<=3}
    scalars = {i for d,i in used if d==1} | {0}
    absent = next((i for i in range(q+1) if i not in scalars), None)
    if absent is not None:
        scalars.add(absent)
    base = counts[((1,0,1),)]
    line_difference = gcd(q*q, *(counts[((1,i,1),)]-base for i in scalars))
    square = q*q // line_difference
    for a in scalars:
        if square == q*q:
            return short, square
        product_terms = [(n*(-q)**sum((d,i)==(1,a) for d,i,k in shape),shape)
                         for n,shape in terms]
        full,_ = rank_seven_third["recovery"](q,product_terms,rank=7)
        square = lcm(square, gcd(full,q*q))
    if square != q*q:
        square = lcm(square, pure_triple_order(q,p,counts,used))
    return short, square


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("q", type=int)
    parser.add_argument("--term", nargs=2, action="append", default=[], metavar=("COEFFICIENT","CLASS"))
    args = parser.parse_args()
    try:
        inventory = rank_five["orbit_inventory"](args.q,7)
        terms = [(int(n),rank_five["parse_class"](s,inventory)) for n,s in args.term]
        orders = lower_orders(args.q,terms)
    except ValueError as error:
        parser.error(str(error))
    print("orders in the q and q-squared tests:", *orders)
