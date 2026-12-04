"""Orbit sums of signed Hall polynomials through a specified weight, with reserved scalar labels."""

from collections import Counter
from functools import cache
from math import factorial, prod
from itertools import permutations
from pathlib import Path
from runpy import run_path


# At rank r a top centralizer loses at most r*(r-1)/2 powers of Y.
RANK = globals().get("RANK",7)
LIMIT = globals().get("LIMIT",32)
hall = run_path(str(Path(__file__).with_name("rank-six-fourth-q4.py")), init_globals={"LIMIT":LIMIT})
add, multiply, term, inverse = (hall[k] for k in ("add","multiply","term","inverse"))
SCALE = factorial(RANK)
parts, subgroup = hall["partitions"], hall["subgroup"]
atoms = sorted((d,part) for n in range(1,RANK+1) for d in range(1,n+1)
               if n%d==0 for part in parts(n//d,RANK))


def coefficient(poly, degree):
    return poly[degree] if degree < len(poly) else 0


@cache
def residual(n, start=0):
    if n == 0:
        return ((),)
    return tuple((atoms[i],)+r for i in range(start,len(atoms))
                 if (size:=atoms[i][0]*sum(atoms[i][1]))<=n for r in residual(n-size,i))


@cache
def profiles(n, pins=1, antisymmetric=False):
    if antisymmetric and pins<2:
        raise ValueError("use at least two reserved labels for alternation")
    if pins==0:
        return tuple(((),r) for r in residual(n))
    return tuple(((part,)+fixed,rest) for i in range(n+1) for part in parts(i,RANK)
                 for fixed,rest in profiles(n-i,pins-1,False)
                 if not antisymmetric or (part > fixed[0] and all(x>y for x,y in zip(fixed,fixed[1:]))))


def key(shape):
    fixed,rest = shape
    def code(t):
        return "".join(map(str,t)) or "-"
    return "/".join([code(t) for t in fixed]+[f"{d}:{code(t)}" for d,t in rest])


@cache
def centralizer(shape):
    fixed,rest = shape
    return hall["centralizer"](((),(),tuple((1,t) for t in fixed if t)+rest))


@cache
def count(large, small, over_large, antisymmetric=False):
    """Sums at a fixed ambient type are raw. Sums at a fixed submodule are scaled by RANK!."""
    larger, big_slots = large
    smaller, small_slots = small
    if len(larger)!=len(smaller):
        raise ValueError("the two types use different numbers of reserved labels")

    def at_reserved(slots):
        v = (1,)
        for a,b in zip(slots,smaller):
            v = multiply(v,subgroup(1,a,b))
        return v

    if antisymmetric:
        result = ()
        for perm in permutations(range(len(larger))):
            sign = (-1)**sum(x>y for i,x in enumerate(perm) for y in perm[i+1:])
            result = add(result,at_reserved(tuple(larger[j] for j in perm)),sign)
    else:
        result = at_reserved(larger)
    divisor = 1
    for d in range(1,RANK+1):
        big = tuple(part for e,part in big_slots if e==d)
        tiny = tuple(part for e,part in small_slots if e==d)
        if not result or len(big)<len(tiny):
            return ()
        if not big:
            continue
        result = multiply(result,hall["matching"](d,big,tiny))
        divisor *= prod(factorial(m) for m in Counter(big if over_large else tiny).values())
        if over_large:
            available = hall["fixed_points"](d)
            for k in range(len(tiny),len(big)):
                result = multiply(result,add(available,(-d*(k+(len(larger) if d==1 else 0)),)))
                divisor *= d
    if over_large:
        scale,rem = divmod(SCALE,divisor)
        if rem:
            raise ArithmeticError(("orbit denominator",divisor))
        return tuple(scale*x for x in result)
    if any(x%divisor for x in result):
        raise ArithmeticError("nonintegral submodule profile average")
    return tuple(x//divisor for x in result)
