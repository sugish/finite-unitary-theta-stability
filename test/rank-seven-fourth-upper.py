"""Verify rank-seven upper relations on unlabelled and one-scalar orbit sums."""

from functools import cache
from math import gcd
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
RANK = globals().get("RANK",7)
SHIFT = RANK*(RANK-1)//2
hall = run_path(str(HERE/"rank-seven-fourth-profile.py"),
                init_globals={"RANK":RANK,"LIMIT":SHIFT+13,
                              "FIXED_DEGREES":globals().get("FIXED_DEGREES")})
linear = run_path(str(HERE/"rank-six-fourth-q4-split.py"))
profiles, key, centralizer, count = (hall[k] for k in ("profiles","key","centralizer","count"))
add, mul, term, inverse, coefficient = (hall[k] for k in ("add","multiply","term","inverse","coefficient"))
pairs = {"x":(RANK-4,RANK),"u":(RANK-3,RANK-1),"y":(RANK-3,RANK),
         "v":(RANK-2,RANK-1),"z":(RANK-2,RANK),"t":(RANK-1,RANK)}
weight = {"x":0,"u":0,"y":1,"v":1,"z":2,"t":3}
scale = hall["SCALE"]


@cache
def inventories(pins):
    lower = {key(t):(j,t) for j in range(RANK) for t in profiles(j,pins)}
    marks = {n+":"+key(t):(n,t) for n,j in weight.items() for t in profiles(j,pins)}
    return lower, marks, profiles(RANK,pins)


@cache
def top(s, mu, j):
    v,cs = centralizer(s)
    w,cm = centralizer(mu)
    return mul(term(SHIFT+w-v,(-1)**(RANK+j+1)),mul(count(s,mu,False),mul(cm,inverse(cs))))


def highs(pins, n, shape):
    fixed,rest = shape
    one = (1,)
    if n=="t" and (fixed in ((),((),)) and rest==((1,(3,)),) or fixed==((3,),) and not rest):
        scalar = one
    else:
        scalar = ()
    quadratic = one if n=="z" and fixed in ((),((),)) and rest==((2,(1,)),) else ()
    if not pins:
        return [scalar, quadratic]
    differences = [(0,1) if fixed==((1,),) else (-1,) for _ in (0,1)]
    return [differences[0] if n=="y" else (), differences[1] if n=="v" else (), scalar, quadratic]


def row(pins, power, target, cert):
    lower, marks, sources = inventories(pins)
    den, data = cert["den"],cert["inputs"]
    high_marks = globals().get("HIGH_MARKS", highs)
    extra = len(high_marks(pins, "x", next(iter(marks.values()))[1]))
    if den<=0 or set(data)-set(lower)-{f"high{j}" for j in range(extra)}:
        raise ArithmeticError("unknown input profile or denominator")
    if power==3 and any(k.startswith("high") for k in data):
        raise ArithmeticError("unconditional cubic relation has an added generator")
    support = [(j,t,tuple(data[k])) for k,(j,t) in lower.items() if k in data]
    upper = {}
    for s in sources:
        v = ()
        for j,t,w in support:
            v = add(v,mul(w,top(s,t,j)))
        if any(v[:SHIFT]):
            raise ArithmeticError(("negative top coefficient",target,key(s)))
        if v[SHIFT:]:
            upper[s] = v[SHIFT:]
    output = []
    for k,(n,t) in marks.items():
        lo,hi = pairs[n]
        v = ()
        for j,mu,w in support:
            if j in (lo,hi):
                v = add(v,mul(w,count(mu,t,True)),1 if j==lo else -1)
        if hi==RANK:
            for mu,w in upper.items():
                v = add(v,mul(w,count(mu,t,True)),-1)
        if power==2:
            for i,h in enumerate(high_marks(pins,n,t)):
                order = globals().get("HIGH_ORDERS", [power]*extra)[i]
                v = add(v,mul(term(order,scale),mul(h,tuple(data.get(f"high{i}",())))))
        if any(v[:power]) or coefficient(v,power)!=int(k==target)*den*scale:
            raise ArithmeticError(("leading matrix",target,k))
        output.append(v)
    return den,output


def required(pins, power, p, name):
    if not pins:
        return name=="v:1:1"
    if power==3:
        return name in {n+":"+s for n in ("y","v") for s in ("1","-/1:1")} or name=="t:3"
    if p==2:
        return name not in {"v:1","z:-/1:1/1:1","t:1/1:1/1:1"}
    if p==3:
        return name not in {"t:-/1:1/1:1/1:1","t:-/3:1"}
    return True


def run(case, rows, pins, powr):
    marks = inventories(pins)[1]
    if set(rows)!=set(marks):
        raise ArithmeticError("missing signed row")
    coeffs = [row(pins,powr,k,rows[k]) for k in marks]
    if case==0:
        for d,_ in coeffs:
            while gcd(d,210)>1:
                d//=gcd(d,210)
            if d!=1:
                raise ArithmeticError("additional exceptional prime")
        print(f"q^{powr}, {pins} pin: identity leading matrix for p>7.")
        return
    val=linear["valuation"]
    bad=[i for i,(d,v) in enumerate(coeffs) if d%case==0]
    picks=[i for i,k in enumerate(marks) if required(pins,powr,case,k)]
    if not picks or any(val(d,case)>1 for d,_ in coeffs) or set(picks)&set(bad):
        raise ArithmeticError(("target source denominator",list(marks),bad,picks))
    cap=max(val(scale*d,case) for d,_ in coeffs)
    for f in range(2 if case==2 else 1,cap+1):
        q=case**f
        matrix=[]
        for d,raw in coeffs:
            w=val(scale*d,case)
            line=[]
            for series in raw:
                residue=sum(coefficient(series,powr+j)*q**j for j in range(w//f+1))
                a,rem=divmod(residue,case**w)
                if rem:
                    raise ArithmeticError(("nonintegral normalized matrix",q,powr))
                line.append(a*pow(scale*d//case**w,-1,case)%case)
            matrix.append(line)
        inv=linear["inverse_mod"](matrix,case)
        if any(inv[i][j] for i in picks for j in bad):
            raise ArithmeticError(("nonintegral inverse on a chosen row",q,powr))
    print(f"q^{powr}, {pins} pin: {len(picks)} target rows at p={case}; all extension degrees.")


if __name__=="__main__":
    for pins,suffix in ((1,"one"),):
        with gzip.open(HERE/f"rank-seven-fourth-upper-{suffix}.json.gz","rt",encoding="ascii") as stream:
            data=json.load(stream)
        expected={(2,2)} if not pins else {(k,p) for k in (2,3) for p in (0,2,3,5,7)}
        if {tuple(map(int,k.split(":"))) for k in data} != expected:
            raise ArithmeticError("incomplete prime coverage")
        for k,b in data.items():
            powr,p=map(int,k.split(":"))
            run(p,b,pins,powr)
