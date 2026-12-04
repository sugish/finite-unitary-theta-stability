"""Stream labelled fourth-boundary source relations in rank >=7 and compute one primary component.

Each top indicator is diagonal in the top signed injections. Eliminate it
on its own source type, and constrain the same top coefficient to be integral in
Z_(ell). H, the ell-part of |U7|, clears every such coefficient. This algorithm
uses actual source types and centralizers throughout; it needs no proposed
invariant factors, symmetry reduction, or lower-rank detector formulas.
"""

import argparse
from collections import Counter
from functools import cache
from math import gcd, lcm, prod
from pathlib import Path
from runpy import run_path


here = Path(__file__).resolve().parent
fourth = run_path(str(here.parent / "tools" / "fourth-boundary.py"))
source = fourth["third"]
arith = source["arithmetic"]
smith = run_path(str(here / "rank-six-fourth-hall.py"))["primary_diagonal"]


def compute(q, ell, power, combinations=(), inspect_marks=False, rank=7):
    if rank < 7:
        raise ValueError("source rank must be at least seven")
    if not source["prime_power"](q) or ell < 2 or list(arith["prime_divisors"](ell)) != [ell] or power < 1:
        raise ValueError("expected a prime power q, a prime, and positive precision")
    combinations = [[(n,tuple(blocks)) for n,blocks in combo] for combo in combinations]
    inventory = fourth["labels"]["orbit_inventory"](q,rank)
    for combo in combinations:
        for _,blocks in combo:
            if sum(d*k for d,i,k in blocks)!=rank:
                raise ValueError(f"each source class must have weight {rank}")
            if any(k < 1 or not (0 <= i < inventory.get(d,0)) for d,i,k in blocks):
                raise ValueError("invalid orbit label or block length for this field")
    degrees = arith["orbit_degrees"](q, rank)
    levels = arith["class_types"](degrees, rank)
    lower = {t:j for j in range(rank) for t in levels[j]}
    positions = {t:i for i,t in enumerate(lower)}
    marks = [(j,t) for j in (1,2,3) for t in levels[j]]
    keys = [("x",()),("u",())]
    keys.extend((name,t) for j,t in marks for name in {1:("y","v"),2:("z",),3:("t",)}[j])
    index = dict(zip(keys, range(len(keys))))
    columns = {t:index[{1:"y",2:"z",3:"t"}[j],t] for j,t in marks}
    width = len(keys)
    group_order = q**(rank*(rank-1)//2)*prod(q**j-(-1)**j for j in range(1,rank+1))
    period = source["primary_part"](group_order, ell)
    precision = ell**power
    modulus = period*precision
    # Each accumulator lane is a sum of at most max(#upper,#lower)+1 products
    # of two residues mod H*precision. Padding prevents overflow into its neighbour.
    lane = (2*modulus.bit_length()+(len(levels[rank])+len(lower)+2).bit_length()+7)//8
    slots = [1 << (8*lane*j) for j in range(width)]

    def pack(vals):
        return int.from_bytes(b"".join((z%modulus).to_bytes(lane,"little") for z in vals),"little")

    def unpack(value):
        raw = value.to_bytes(lane*width,"little")
        return [int.from_bytes(raw[i:i+lane],"little") for i in range(0,len(raw),lane)]

    @cache
    def central_shape(profile):
        ds = [d for d,part in profile]
        return arith["centralizer"](q, ds, tuple((j,k) for j,(_,part) in enumerate(profile) for k in part))

    def central(t):
        parts = {}
        for i,k in t:
            parts.setdefault(i,[]).append(k)
        return central_shape(tuple(sorted((degrees[i],tuple(v)) for i,v in parts.items())))

    # Top indicators have entries (-1)^(rank+1) B on x,y,z,t and zero on u,v.
    def indicator(counts):
        return slots[0]+sum((n%modulus)*slots[columns[s]] for s,n in counts.items() if s in columns)

    aut = [(-1)**j*central(t) for t,j in lower.items()]
    lifted = []
    for t,j in lower.items():
        c = source["subgroup_counts"](t,degrees,q)
        row = fourth["paired_row"](j,rank,c,marks)
        lifted.append(pack([period*n for n in row]))

    def constraints():
        for t in levels[rank]:
            c = central(t)
            primary = source["primary_part"](c,ell)
            reciprocal = (-1)**rank*(period//primary)*pow(c//primary,-1,modulus)
            counts = source["subgroup_counts"](t,degrees,q)
            packed = indicator(counts)
            coeff = {}
            for s,n in counts.items():
                if s == t:
                    continue
                i = positions[s]
                value = aut[i]*n
                lifted[i] += (reciprocal*value%modulus)*packed
                if value%primary:
                    coeff[i] = value
            if coeff:
                yield primary, coeff

    print(f"rank={rank}, q={q}: {len(levels[rank])} labelled sources; {len(lower)} lower types; {width} marks",flush=True)
    kernel = source["constraint_kernel"](constraints(),len(lower),ell,period)
    for i,row in enumerate(lifted):
        lifted[i] = pack(unpack(row))

    def relations():
        # H times every lower basis vector and all kernel elements mod H span
        # the localized source kernel. For the former, the H scaling cancels.
        for row in lifted:
            yield [z%precision for z in unpack(row)]
        for vector in kernel:
            if not vector:
                continue
            raw = sum((v%modulus)*lifted[i] for i,v in vector.items())
            vals = unpack(raw)
            if any(v%period for v in vals):
                raise ArithmeticError("uncleared localized source coefficient")
            yield [v//period%precision for v in vals]

    probes = []
    starts = {d:degrees.index(d) for d in set(degrees)}
    for combo in combinations:
        row = [0]*width
        for n,terms in combo:
            raw = tuple(sorted((starts[d]+i,k) for d,i,k in terms))
            vals = unpack(indicator(source["subgroup_counts"](raw,degrees,q)))
            row = [x+(-1)**(rank+1)*n*y for x,y in zip(row,vals)]
        probes.append(row)
    if inspect_marks:
        probes.extend([int(i==j) for j in range(width)] for i in range(width))
    factors, images = smith(relations(),width,ell,power,probes)
    if max(factors) >= precision:
        raise ArithmeticError("increase --power to separate the largest Smith pivot")
    finite = [d for d in factors if d>1]
    orders = [lcm(*(d//gcd(d,c) for d,c in zip(finite,row,strict=True))) for row in images]
    return Counter(finite), orders[:len(combinations)], dict(zip(keys,orders[len(combinations):]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("q",type=int,help="field size")
    parser.add_argument("--rank",type=int,default=7,help="source rank, at least seven")
    parser.add_argument("--prime",type=int,help="Smith prime (default: defining characteristic)")
    parser.add_argument("--power",type=int,help="strict precision bound in powers of the Smith prime")
    parser.add_argument("--term",nargs=2,action="append",default=[],metavar=("COEFF","CLASS"))
    parser.add_argument("--marks",action="store_true",help="also report orders on the marked generators")
    args = parser.parse_args()
    if not source["prime_power"](args.q):
        parser.error("q must be a prime power")
    p = next(arith["prime_divisors"](args.q))
    ell = p if args.prime is None else args.prime
    if ell < 2 or list(arith["prime_divisors"](ell)) != [ell]:
        parser.error("--prime must be prime")
    f = 0
    field = args.q
    while field > 1:
        field //= p
        f += 1
    power = 4*f+1 if args.power is None else args.power
    if args.rank < 7:
        parser.error("source rank must be at least seven")
    inv = fourth["labels"]["orbit_inventory"](args.q,args.rank)
    try:
        terms = [(int(n),fourth["labels"]["parse_class"](t,inv)) for n,t in args.term]
        mult,order,marks = compute(args.q,ell,power,[terms] if terms else [],args.marks,rank=args.rank)
    except ValueError as exc:
        parser.error(str(exc))
    print(f"primary multiplicities at {ell}: {dict(sorted(mult.items()))}")
    if terms:
        print("primary part of least recovery multiplier:",order[0])
    if marks:
        for mark,v in marks.items():
            print("mark",mark,"primary order",v)
