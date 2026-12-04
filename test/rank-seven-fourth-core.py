"""Two-alphabet rank-seven core identities at all primes away from the field characteristic."""

from functools import cache
from fractions import Fraction
from math import factorial, gcd, lcm
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
sym = run_path(str(HERE / "fourth-boundary-core-identity.py"))
core = run_path(str(HERE.parent / "tools" / "fourth-boundary-core.py"))
Poly, Q = sym["Poly"], sym["Q"]
# Monic associates of the cyclotomic polynomials Phi_d(-q).
PHI = {3: (1,-1,1), 4: (1,0,1), 5: (1,-1,1,-1,1),
       6: (1,1,1), 7: (1,-1,1,-1,1,-1,1)}


def divide(a, b):
    """Euclidean division over the rationals."""
    rem = list(a)
    out = [0] * max(0, 1 + len(a) - len(b))
    for j in reversed(range(len(out))):
        out[j] = Fraction(rem[j+len(b)-1], b[-1])
        if out[j]:
            for k,c in enumerate(b):
                rem[j+k] -= out[j]*c
    return Poly(out), Poly(rem)


class Cyclotomic:
    def __init__(self, d, thick=False):
        self.d = d
        self.phi = Poly(PHI[d])
        self.mod = self.phi**2 if thick else self.phi

    def reduce(self, a):
        return divide(a, self.mod)[1] if len(a) >= len(self.mod) else Poly(a)

    def mul(self, a, b):
        return self.reduce(a*b)

    @cache
    def inverse(self, a):
        if not a:
            return None
        r,s = self.mod, a
        v,w = Poly(), Poly(1)
        while s:
            u,t = divide(r,s)
            r,s,v,w = s,t,w,v-u*w
        if len(r) != 1:
            return None
        v = Poly(Fraction(c,r[0]) for c in v)
        # The order d of -q divides ell-1, so all rational primes <=d are units.
        small = factorial(self.d)
        for x in v:
            den = x.denominator
            while gcd(den, small)>1:
                den //= gcd(den, small)
            if den != 1:
                return None
        if self.mul(v,a) != Poly(1):
            raise ArithmeticError("incorrect cyclotomic inverse")
        return v

    def eliminate(self, rows, columns):
        rows = [{k:z for k,v in row.items() if (z:=self.reduce(v))} for row in rows]
        rows = [r for r in rows if r]
        while rows:
            pivot = None
            for i,r in enumerate(rows):
                if pivot is not None and len(r) > pivot[0]:
                    continue
                for j,a in r.items():
                    inverse = self.inverse(a)
                    if inverse is None:
                        continue
                    cost = (len(r), len(inverse), len(a), i, j)
                    if pivot is None or cost < pivot:
                        pivot = cost
            if pivot is None:
                # A column may generate the unit ideal without containing a unit entry.
                # Seek a scalar pivot in its Z-span together with the powers of q.
                for j in sorted(columns):
                    combined = self.column_unit(rows, j)
                    if combined is not None:
                        rows.append(combined)
                        pivot = (len(combined), 1, 1, len(rows)-1, j)
                        break
                if pivot is None:
                    break
            _,_,_,i,j = pivot
            basis = rows.pop(i)
            inv = self.inverse(basis[j])
            basis = {k:self.mul(v,inv) for k,v in basis.items() if k!=j}
            columns.remove(j)
            tail = []
            for row in rows:
                if j in row:
                    factor = row.pop(j)
                    for k,v in basis.items():
                        val = row.get(k,Poly()) - self.mul(factor,v)
                        if val:
                            row[k] = val
                        else:
                            row.pop(k,None)
                if row:
                    tail.append(row)
            rows = tail
        return rows

    def column_unit(self, rows, j):
        basis = {}

        def combination(a, x, b, y):
            return {k:v for k in x.keys() | y.keys()
                    if (v:=a*x.get(k,Poly()) + b*y.get(k,Poly()))}

        for r in sorted(rows, key=len):
            if j not in r:
                continue
            for h in range(len(self.mod)-1):
                power = Q**h
                work = {k:self.mul(v,power) for k,v in r.items()}
                scale = lcm(*(v.denominator for v in work[j]))
                if scale != 1:
                    work = {k:scale*v for k,v in work.items()}
                while j in work and work[j]:
                    col = len(work[j])-1
                    n = int(work[j][-1])
                    if col == 0 and self.inverse(work[j]) is not None:
                        return work
                    if col not in basis:
                        basis[col] = work
                        break
                    pivot = basis[col]
                    z = int(pivot[j][-1])
                    if n % z == 0:
                        work = combination(1,work,-(n//z),pivot)
                    else:
                        g,a,b = sym['bezout'](z,n)
                        basis[col] = combination(a,pivot,b,work)
                        if col == 0 and self.inverse(basis[col][j]) is not None:
                            return basis[col]
                        work = combination(z//g,work,-(n//g),pivot)
        return None


def certify(relations, width, name, divisors, expected_widths, order_four, orders):
    universe = set(range(width))
    rows = sym["clear_units"](relations,universe)
    for sign in (-1,1):
        columns = universe.copy()
        local = sym["local_units"](rows,columns,sign)
        widths = [len(columns)]
        for div in divisors:
            divided = [{k:v.exact(div) for k,v in r.items()} for r in local]
            local = sym["local_units"](divided,columns,sign)
            widths.append(len(columns))
        if widths!=expected_widths or local:
            raise ArithmeticError(("failed q=+/-1 identity",name,sign,widths))
    print(f"{name}: at q=+/-1 remaining Smith columns {expected_widths}",flush=True)
    for d in orders:
        columns = universe.copy()
        ring = Cyclotomic(d, d==4)
        local = ring.eliminate(rows,columns)
        expected = order_four if d==4 else 0
        if len(columns) != expected:
            raise ArithmeticError(("incomplete cyclotomic reduction",name,d,len(columns),expected))
        if expected:
            divided = []
            for r in local:
                row = {}
                for k,v in r.items():
                    u,rem=divide(v,ring.phi)
                    if rem:
                        raise ArithmeticError(("missing cyclotomic factor",name,k,rem))
                    row[k]=u
                divided.append(row)
            if Cyclotomic(d).eliminate(divided,columns) or columns:
                raise ArithmeticError(("additional cyclotomic power",name))
        print(f"{name}, ord(-q)={d}: {expected} factors of Phi_{d}(-q)",flush=True)


def check(rank):
    stable,boundary = core["matrices"](Q,rank,3)
    width = len(stable[0])
    basis = sym["stable_echelon"](sym["sparse"](stable),width)
    relations = [sym["coordinates"](r,basis) for r in sym["sparse"](boundary)]
    m, M, A = Q+1, Q**2-1, Q**2+1
    divisors = [M] + {4:[], 5:[], 6:[A], 7:[m*A,Q-1]}[rank]
    widths = {4:[1,0], 5:[2,0], 6:[5,1,0], 7:[10,2,1,0]}[rank]
    certify(relations,width,f"source {rank}",divisors,widths,{4:0,5:0,6:1,7:2}[rank],PHI)
    if rank == 7:
        # Newton's identity p_n = n D_n - sum_{i<n} p_i D_{n-i}.
        powers = [{}]
        for n in range(1,8):
            poly = {(n,): n}
            for i in range(1,n):
                for mu,x in powers[i].items():
                    key = tuple(sorted(mu+(n-i,)))
                    poly[key] = poly.get(key,0)-x
            powers.append(poly)
        for name, vector, extra in (("simple septic",powers[7],m*A),
                                    ("one scalar block",{(7,):1},M*A),
                                    ("scalar blocks 6 and 1",{(1,6):-Q,(7,):Q+1},m*A)):
            raw = {j:Poly(vector[k]) for j,k in enumerate(core["types"](7)) if vector.get(k)}
            row = sym["coordinates"](raw,basis)
            certify(relations+[row],width,name,[M,extra],[9,1,0],1,[4])


if __name__ == "__main__":
    import argparse
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--rank", choices=range(4,8), type=int)
    a = p.parse_args()
    for rank in ([a.rank] if a.rank else range(4,8)):
        check(rank)
