"""Check the low defining-characteristic tests on labelled Hall rows."""

import argparse
from collections import Counter
from math import gcd, lcm
from pathlib import Path
from random import Random
from runpy import run_path


HERE = Path(__file__).resolve().parent
low = run_path(str(HERE.parent / "tools" / "rank-seven-fourth-local-tests.py"))


def check(q):
    p = next(low["arithmetic"]["prime_divisors"](q))
    rng = Random(911*q)
    pool = [((1,0,3),), ((1,0,2),(1,1,1)), ((1,0,1),(1,1,1),(1,2,1)), ((3,0,1),)]
    if q > 2:
        pool.append(((1,1,1),(2,0,1)))
    labels = {(d,i) for shape in pool for d,i,k in shape}
    trials = []
    for scale in (1,p,q,q*p,q*q):
        for _ in range(3):
            trials.append(Counter({t:scale*rng.randrange(-q*q,q*q) for t in pool}))
    trials.append(Counter({pool[0]:1}))
    for counts in trials:
        compact = low["pure_triple_order"](q,p,counts,labels)
        complete = low["pure_triple_order"](q,p,counts,labels,False)
        if compact != complete:
            raise ArithmeticError((q, counts, compact, complete))
    cases = 0
    if q in (2,3):
        _, types, recovery = low["old"]["fourth"]["recovery_data"](q,7)
        degrees = low["arithmetic"]["orbit_degrees"](q,7)
        offsets = {d:degrees.index(d) for d in set(degrees)}
        actual = [tuple((degrees[i],i-offsets[degrees[i]],k) for i,k in t) for t in types]
        for _ in range(100):
            terms = [(rng.randrange(-q*q,q*q),rng.randrange(len(types))) for _ in range(4)]
            _, order = recovery(terms)
            outputs = low["lower_orders"](q,[(a,actual[i]) for a,i in terms])
            if order % lcm(*outputs) or q % outputs[0] or q*q % outputs[1]:
                raise ArithmeticError((q,terms,order,outputs))
            cases += 1
    print(f"q={q}: {len(trials)} compressed/full cubic gcds agree, {cases} signed Smith containment tests")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("q", type=int, nargs="*")
    for q in parser.parse_args().q or (2,3,4,5,7,8):
        check(q)
