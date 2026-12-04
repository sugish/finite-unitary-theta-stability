"""Cyclic sums of signed double-line marks on U_7(q) classes, modulo q^3."""

from collections import Counter
from itertools import combinations, islice
from math import gcd
from pathlib import Path
from runpy import run_path


marked = run_path(str(Path(__file__).with_name("rank-six-fourth-local-tests.py")))


def cube_order(q, terms):
    """Order in the joint triangle tests for a combination of inverse class labels."""
    counts = Counter()
    used = {0}
    for n, shape in terms:
        if not n:
            continue
        for sub, value in marked["submarks"](q, tuple(sorted(shape))).items():
            if len(sub)!=3 or any(d!=1 or k!=1 for d,i,k in sub):
                continue
            multiplicity = Counter(i for d,i,k in sub)
            if sorted(multiplicity.values())!=[1,2]:
                continue
            i,j = sorted(multiplicity, key=multiplicity.get, reverse=True)
            counts[i,j] += n*value
            used.update((i,j))
    if not counts:
        return 1
    # Relabellings fixing the input marks and 0 permute the unused labels.
    absent = islice((i for i in range(q+1) if i not in used),2)
    labels = sorted((used | set(absent)) - {0})
    period = q**3
    divisor = period
    for a,b in combinations(labels,2):
        value = (counts[a,b]-counts[b,a]+counts[b,0]-counts[0,b]
                 +counts[0,a]-counts[a,0])
        divisor = gcd(divisor,value)
    return period//divisor
