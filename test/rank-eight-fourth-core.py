"""Universal fourth-boundary two-alphabet core checks in source rank eight."""

import argparse
from fractions import Fraction
from math import comb, factorial, gcd, lcm
from pathlib import Path
from random import Random
from runpy import run_path


HERE = Path(__file__).resolve().parent
seven = run_path(str(HERE / "rank-seven-fourth-core.py"))
sym, core, Q, Poly = (seven[k] for k in ("sym","core","Q","Poly"))
# Y = sign+2t. At 2 choose the sign with q=sign mod 4, so t is integral and even.
PRECISION = 8


def at_sign(a, sign):
    return Poly(2**h * sum(c*comb(i,h)*sign**(i-h) for i,c in enumerate(a) if i>=h)
                for h in range(PRECISION))


def truncate(a, length):
    return Poly(a[:length])


def inverse(a, length):
    if not a or abs(a[0]) != 1:
        raise ArithmeticError("nonunit at the expansion point")
    v = [a[0]]
    for j in range(1,length):
        v.append(-a[0]*sum(a[k]*v[j-k] for k in range(1,min(j+1,len(a)))))
    return Poly(v)


def series_units(rows, cols, length, probes=()):
    while rows:
        # A short existing unit keeps the coefficients of all Schur complements small.
        def cost(vec):
            return (max(abs(c).bit_length() for p in vec.values() for c in p),len(vec))
        choices = [(cost(row),j,row) for row in rows if row
                   for j,v in row.items() if abs(v[0])==1]
        pivot = min(choices,key=lambda t:t[:2]) if choices else None
        for j in (sorted(cols) if pivot is None else ()):
            z, combination = 0, {}
            for row in sorted((r for r in rows if j in r),key=lambda r:(abs(r[j][0]),len(r))):
                entry = row.get(j)
                if not entry or not entry[0] or z and entry[0]%z==0:
                    continue
                z,a,b = sym["bezout"](z,entry[0])
                combination = sym["subtract"]({k:a*v for k,v in combination.items() if a},-b,row)
                if z==1:
                    weight = cost(combination)
                    if pivot is None or weight < pivot[0]:
                        pivot = weight,j,combination
                    break
        if pivot is None:
            if gcd(*(abs(v[0]) for row in rows for v in row.values())) != 1:
                break
            # A unit ideal can require adding two columns first. Perform an
            # integral column addition on every relation and every test vector.
            shear = None
            for a in sorted(cols):
                for b in sorted(cols-{a}):
                    for scale in (1,-1,2,-2,3,-3,5,-5):
                        if gcd(*(r.get(a,(0,))[0]+scale*r.get(b,(0,))[0] for r in rows))==1:
                            shear = a,b,scale
                            break
                    if shear: break
                if shear: break
            if not shear:
                raise ArithmeticError('missing unimodular column addition')
            a,b,scale = shear
            for row in [*rows,*probes]:
                if b in row:
                    v = row.get(a,0)+scale*row[b]
                    if v: row[a]=v
                    else: row.pop(a,None)
            continue
        _,j,vec = pivot
        unit = inverse(vec[j],length)
        if truncate(unit*vec[j],length) != Poly(1):
            raise ArithmeticError('unit inverse')
        tail = {k:truncate(v*unit,length) for k,v in vec.items() if k!=j}
        project(probes, j, {k:v[0] for k,v in tail.items() if v and v[0]})
        cols.remove(j)
        reduced = []
        for row in rows:
            if j in row:
                c = row[j]
                row = dict(row)
                del row[j]
                for k,v in tail.items():
                    value = row.get(k,Poly()) - truncate(c*v,length)
                    if value: row[k]=value
                    else: row.pop(k,None)
            if row: reduced.append(row)
        rows = reduced
    return rows


def divide_series(a, divisor, length):
    start = next(i for i,x in enumerate(divisor) if x)
    if any(a[:start]):
        raise ArithmeticError("missing factor at the expansion point")
    c = divisor[start:]
    v = []
    for j in range(length-start):
        total = a[j+start] if j+start < len(a) else 0
        total -= sum(c[h]*v[j-h] for h in range(1,min(j+1,len(c))))
        value, rem = divmod(total,c[0])
        if rem:
            raise ArithmeticError(("nonintegral truncated factor", a,divisor,j))
        v.append(value)
    out = Poly(v)
    if truncate(out*divisor,length)!=a:
        raise ArithmeticError("incorrect series division")
    return out


def project(probes, j, tail):
    for row in probes:
        value = row.pop(j,0)
        if value:
            for k,v in tail.items():
                a = row.get(k,0) - value*v
                if a: row[k]=a
                else: row.pop(k,None)


def close_to_sign(rows, cols, sign, divisors, expected, probes=()):
    length = PRECISION
    candidate = [{k:v for k,p in row.items() if (v:=at_sign(p,sign))} for row in rows]
    candidate = series_units([r for r in candidate if r],cols,length,probes)
    widths = [len(cols)]
    for d in divisors:
        series = at_sign(d,sign)
        divided = [{j:v for j,x in row.items() if (v:=divide_series(x,series,length))}
                   for row in candidate]
        length -= next(i for i,x in enumerate(series) if x)
        candidate = series_units([r for r in divided if r],cols,length,probes)
        widths.append(len(cols))
        if probes and len(cols)==1:
            j, = cols
            vals = [r.get(j,0) for r in probes]
            want=[int(all(i>0 for i in typ)) for typ in core['types'](8)]
            if sign==1:
                vals = [v%2 for v in vals]
            if vals != want and vals != [-x for x in want]:
                raise ArithmeticError(('top augmentation',set((a,b) for a,b in zip(vals,want))))
    if candidate or widths!=expected:
        raise ArithmeticError(("local widths",sign,widths,expected))


def independent_minor(rows, width, expected, rng):
    """A modular pivot search proposes an integer minor; its exact determinant certifies it."""
    modulus = 1009
    basis, pivots, chosen = {}, [], []
    columns = rng.sample(range(width),width)
    for idx in rng.sample(range(len(rows)),len(rows)):
        v = [x%modulus for x in rows[idx]]
        for j in pivots:
            if v[j]:
                a = v[j]
                v = [(x-a*y)%modulus for x,y in zip(v,basis[j])]
        j = next((i for i in columns if v[i]),None)
        if j is not None:
            inv = pow(v[j],-1,modulus)
            basis[j] = [inv*x%modulus for x in v]
            pivots.append(j)
            chosen.append(idx)
            if len(chosen)==expected:
                return chosen, pivots
    raise ArithmeticError('incomplete minor in modular pivot search')


def bareiss(matrix):
    old = 1
    for k in range(len(matrix)-1):
        pivot = matrix[k][k]
        if not pivot:
            raise ArithmeticError('zero minor pivot')
        for v in matrix[k+1:]:
            a = v[k]
            for j in range(k+1,len(v)):
                v[j],rem = divmod(pivot*v[j]-a*matrix[k][j],old)
                if rem: raise ArithmeticError('inexact Bareiss division')
            v[k]=0
        old = pivot
    return matrix[-1][len(matrix)-1]


def cyclotomic(rows, cols, d, remaining):
    phi = Poly(seven['PHI'][d])
    modulus = phi**2 if d==4 else phi
    deg = len(modulus)-1
    idx = sorted(cols)
    width = deg*len(idx)
    vectors = []
    for row in rows:
        pieces = [row.get(j,Poly()).divide(modulus)[1] for j in idx]
        for h in range(deg):
            vectors.append(tuple(x for r in pieces for x in (*r,*([0]*(deg-len(r))))))
            pieces = [(Q*v).divide(modulus)[1] for v in pieces]
    vectors = list(set(vectors)-{(0,)*width})
    rank = width - (len(phi)-1)*remaining
    if rank==0:
        if vectors: raise ArithmeticError('unexpected cyclotomic relation')
        return
    divisor, rng = 0, Random(8172+d)
    for attempt in range(48):
        choice,pivot = independent_minor(vectors,width,rank,rng)
        free = sorted(set(range(width))-set(pivot))
        stacked = [[vectors[i][j] for j in pivot+free] for i in choice]
        det = bareiss(stacked)
        divisor = gcd(divisor,det)
        while (a:=gcd(divisor,factorial(d)))>1:
            divisor //= a
        if divisor==1:
            break
    else:
        raise ArithmeticError(('uncertified index',d,divisor))
    # The gcd of maximal minors certifies saturation after inverting d!.
    # For a deficient matrix, build a full set of exact rational annihilators.
    for j in range(len(free)):
        v = [Fraction(0)]*(rank+len(free))
        v[rank+j] = Fraction(1)
        for i in reversed(range(rank)):
            v[i] = -sum(z*c for z,c in zip(v[i+1:],stacked[i][i+1:]))/stacked[i][i]
        den = lcm(*(x.denominator for x in v))
        annihilator = [0]*width
        for k,x in zip(pivot+free,v):
            annihilator[k]=int(x*den)
        if any(sum(a*b for a,b in zip(r,annihilator)) for r in vectors):
            raise ArithmeticError(('extra rational rank',d))
        # These tests put phi times each standard ring generator in the
        # saturated relation span, making the torsion-free quotient a Z[i]-module.
        if any(sum(c*annihilator[k+t] for t,c in enumerate(phi))
               for k in range(0,width,deg)):
            raise ArithmeticError('extra cyclotomic power')


def check(rank):
    stable,boundary = core["matrices"](Q, rank, 4)
    width = len(stable[0])
    basis = sym["stable_echelon"](sym["sparse"](stable),width)
    full = [sym["coordinates"](r,basis) for r in sym["sparse"](boundary)]
    cols = set(range(width))
    probes = {-1:[],1:[]}
    if rank==8:
        for row in stable[-width:]:
            z = sym['coordinates']({j:Poly(c) for j,c in enumerate(row) if c},basis)
            for sign in probes:
                probes[sign].append({j:v for j,c in z.items() if (v:=sym['value_at'](c,sign))})
    def forward(j,pivot):
        for sign, vectors in probes.items():
            u = sym['value_at'](pivot[j],sign)
            assert abs(u)==1
            project(vectors,j,{k:u*v for k,c in pivot.items() if k!=j and (v:=sym['value_at'](c,sign))})
    rows = sym["clear_units"](full,cols,forward if rank==8 else None)
    m,M,A = Q+1,Q**2-1,Q**2+1
    divisors = [M] + {5:[],6:[],7:[A],8:[A,m]}[rank]
    expected = {5:[1,0],6:[2,0],7:[5,1,0],8:[10,2,1,0]}[rank]
    for sign in (-1,1):
        close_to_sign(rows,cols.copy(),sign,divisors,expected,probes[sign])
        print(f"source {rank}, sign {sign}: {expected} within precision {PRECISION}",flush=True)
    seven["PHI"][8] = (1,0,0,0,1)
    for d in seven["PHI"]:
        number = {7:1,8:2}.get(rank,0) if d==4 else 0
        cyclotomic(rows,cols,d,number)
        print(f"source {rank}, ord(-q)={d}: {number} nonunit columns",flush=True)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rank",choices=range(5,9),type=int)
    args=parser.parse_args()
    for r in ([args.rank] if args.rank else range(5,9)):
        check(r)
