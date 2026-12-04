"""Test the rank-eight spectrum against signed recovery on feasible Hall profiles."""

from collections import Counter
from math import comb, gcd, lcm
from pathlib import Path
from runpy import run_path


root = Path(__file__).resolve().parents[1]
profile = run_path(str(root/'test'/'rank-seven-fourth-profile.py'),init_globals={'RANK':8})
labels = run_path(str(root/'tools'/'rank-five-third-recovery.py'))
local = run_path(str(root/'tools'/'rank-eight-fourth-local-tests.py'))


def multiply(a,b):
    return [sum(a[i]*b[j-i] for i in range(j+1)) for j in range(9)]


def powers(a):
    seq = [[1]+[0]*8]
    for _ in range(8):
        seq.append(multiply(seq[-1],a))
    return seq


def class_counts(q):
    """[t^8] of the scalar-refined unitary type series, grouped by (k,d)."""
    m = q+1
    partitions = nonscalar = [1]+[0]*8
    for j in range(1,9):
        partitions = multiply(partitions,[int(h%j==0) for h in range(9)])
        geom = [0 if h%j else (m*q**(h//j-1) if h else 1) for h in range(9)]
        remove_scalars = [0 if h%j else (-1)**(h//j)*comb(m,h//j) for h in range(9)]
        nonscalar = multiply(multiply(nonscalar,geom),remove_scalars)
    one = powers([0]+[1]*8)
    many = powers([0]+[n-1 for n in partitions[1:]])
    out = Counter()
    for k in range(min(m,8)+1):
        for d in range(min(k,8-k)+1):
            local_shapes = multiply(one[k-d],many[d])
            n = comb(m,k)*comb(k,d)*multiply(nonscalar,local_shapes)[8]
            if n:
                out[k,d] = n
    return out


def labelled_counts(q):
    hall = run_path(str(root/'tools'/'third-boundary.py'))['arithmetic']
    degrees = hall['orbit_degrees'](q,8)
    tally = Counter()
    for typ in hall['class_types'](degrees,8)[8]:
        used = Counter(i for i,h in typ if degrees[i]==1)
        tally[len(used),sum(n>=2 for n in used.values())] += 1
    if tally != class_counts(q):
        raise ArithmeticError(('labelled bivariate type counts',q))
    orders = Counter()
    for (k,d), n in tally.items():
        orders[(q+1)*(q**4-1)*q**4//gcd(q**2,1-k+q*d)] += n
    print(f'q={q}: all {sum(tally.values())} labelled classes, full multiplier counts {dict(sorted(orders.items()))}',flush=True)


def check(p, f):
    q = p**f
    inventory = labels['orbit_inventory'](q,8)
    expected = {q**2,q**3,q**4}
    if f>1 and p<11:
        expected.add(q**4//p)
        if p==2:
            expected.add(q**4//(8 if q==4 else 4))
    seen = set()
    count = 0
    full_support = 0
    for _,slots in profile['profiles'](8,0):
        by_degree = Counter(d for d,_ in slots)
        if any(n>inventory.get(d,0) for d,n in by_degree.items()):
            continue
        used = Counter()
        blocks = []
        for d,partition in slots:
            blocks.extend((d,used[d],h) for h in partition)
            used[d] += 1
        order = lcm(*local['local_orders'](q,[(1,blocks)]))
        if order != local['single_order'](q,blocks):
            raise ArithmeticError(('two scalar counts',q,slots,order))
        seen.add(order)
        count += 1
        full_support += by_degree[1]==q+1
    if seen!=expected:
        raise ArithmeticError(('spectrum',q,seen,expected))
    if full_support!={2:76,3:49,4:18,5:7,7:1}.get(q,0):
        raise ArithmeticError(('full scalar support',q,full_support))
    print(f'q={q}: {count} profiles ({full_support} with full scalar support), characteristic multipliers {sorted(seen)}',flush=True)


if __name__=='__main__':
    for p,f in ((2,1),(3,1),(5,1),(7,1),(11,1),(2,2),(2,3),(2,4),
                (3,2),(3,3),(5,2),(7,2),(11,2)):
        check(p,f)
    for q in (2,3):
        labelled_counts(q)
