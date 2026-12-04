"""The order of a signed class combination in the common Z/q^4 quotient of U8→U12."""

from collections import Counter
from math import gcd


def quartic_order(q, terms):
    """Class labels are triples (orbit degree, label, block length) in inverse coordinates."""
    residue = 0
    for coefficient, blocks in terms:
        counts = Counter(i for d,i,k in blocks if d == 1)
        lines = sum((1-(-q)**size)//(q+1) for size in counts.values())
        residue += coefficient*(1-lines)
    return q**4//gcd(q**4,residue)
