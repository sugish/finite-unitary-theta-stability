"""Check the alternating cubic-mark congruence at the rank-seven fourth boundary."""

from functools import cache
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
hall = run_path(str(HERE/"rank-seven-fourth-profile.py"))
profiles, key, count, centralizer = (hall[k] for k in ("profiles","key","count","centralizer"))
add, mul, term, inverse, coef = (hall[k] for k in ("add","multiply","term","inverse","coefficient"))
double = (((1,1),(1,),()),())


@cache
def ambient_sum(s,t):
    # Three distinct fixed partitions occupy at least three dimensions;
    # the remaining label denominator divides 4!, reducing 7! to 4!.
    raw = count(s,t,True,True)
    if any(v % 210 for v in raw):
        raise ArithmeticError("alternating ambient denominator exceeds 4!")
    return tuple(v//210 for v in raw)


def marked(j,t):
    if j not in (6,7):
        return ()
    w = count(t,double,False,True)
    return w if j==6 else tuple(-v for v in w)


def verify():
    data = json.loads((HERE/"rank-seven-fourth-triangle.json").read_text(encoding="utf8"))
    if set(data)!={"generic","2","3"}:
        raise ArithmeticError("missing triangle characteristic")
    src = profiles(7,3,True)
    lower = [(j,t) for j in range(7) for t in profiles(j,3,True)]
    if len(src)!=206 or len(lower)!=102:
        raise ArithmeticError("incomplete alternating inventory")
    for case,cert in data.items():
        den = cert["denominator"]
        p = None if case=="generic" else int(case)
        if (p and den%p==0) or (not p and 24 % den!=0):
            raise ArithmeticError("an uncovered denominator prime")
        if set(cert["residual"]) - {key(s) for s in src}:
            raise ArithmeticError("unknown alternating top")
        num = {s:add(mul((den,),marked(7,s)),mul(term(3),tuple(cert["residual"].get(key(s),())))) for s in src}
        for j,t in lower:
            w = mul(term(21,-24*den),marked(j,t))
            vt,ct = centralizer(t)
            for s in src:
                b = ambient_sum(s,t)
                if b and num[s]:
                    vs,cs = centralizer(s)
                    v = mul(mul(ct,inverse(cs)),mul(num[s],b))
                    w = add(w,mul(term(21+vt-vs,(-1)**(j+1)),v))
            if any(w[:24]):
                raise ArithmeticError(("surviving low coefficient",case,key(t)))
            if p:
                val = 3 if p==2 else 1
                for f in range(1,val+1):
                    rem=sum(coef(w,24+h)*(p**f)**h for h in range((val-1)//f+1))
                    if rem%p**val:
                        raise ArithmeticError(("insufficient p-adic guard",case,f,key(t)))
                if coef(w,24)%p**val:
                    raise ArithmeticError("first coefficient insufficient for the larger fields")
        print(f"{case}: 206 alternating top profiles, 102 lower profiles; modulus q^3.")
    return True


if __name__=="__main__":
    verify()
