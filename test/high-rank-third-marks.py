"""Check the weight-four corrections for the third boundary in every source rank."""

from collections import Counter
from pathlib import Path
from runpy import run_path


local = run_path(str(Path(__file__).with_name("rank-seven-third-marks.py")))
shapes = local["profiles"]
injection = local["injection_polynomial"]
marks = local["mark_terms"]


# Each row gives the two local partitions, the lowest X-degree, and
# coefficients of the weight in ascending order. X will specialize to -q.
SCALAR = [
    ((1, 1, 1, 1), -1, (-2, 2, -1)),
    ((4,), -1, (1, -1, 1)),
    ((3, 1), -2, (-1, 1)),
    ((2, 2), -2, (1,)),
]

MIXED = [
    ((1, 1, 1, 1), (), -1, (-2, 1, -2)),
    ((), (1, 1, 1, 1), 0, (-1, -1)),
    ((1, 1, 1), (1,), 0, (1, 1)),
    ((4,), (), -1, (1, -1, 1)),
    ((1,), (1, 1, 1), 0, (1,)),
    ((1, 1), (1, 1), 0, (-1, 1)),
    ((3, 1), (), -2, (-1, 1)),
    ((2, 2), (), -2, (1,)),
]


def correction(kind):
    if kind == "mixed":
        return MIXED
    left = [(s, (), start, coeffs) for s, start, coeffs in SCALAR]
    if kind == "quadratic":
        return left + [((), (1, 1), 0, (-1,))]
    # (H - J_b) - (H - J_a) leaves the two scalar corrections only.
    return [((), s, start, coeffs) for s, start, coeffs in SCALAR] + [
        (s, (), start, tuple(-c for c in coeffs)) for s, start, coeffs in SCALAR]


def verify(kind, second_degree):
    rows = correction(kind)
    if any(sum(s) + second_degree*sum(t) != 4 for s, t, _, _ in rows):
        raise ArithmeticError("each correction must have weight four")
    checked = 0
    for size in range(5):
        for a, b in shapes(size, second_degree):
            difference = Counter()
            for s, t, start, coeffs in rows:
                first = injection(a, s, 1)
                second = injection(b, t, second_degree)
                for i, u in first.items():
                    for j, v in second.items():
                        for offset, coefficient in enumerate(coeffs):
                            difference[i+j+start+offset] += u*v*coefficient
            for s, t, (constant, linear) in marks(kind):
                if (a, b) == (s, t):
                    difference[0] -= constant
                    difference[1] -= linear
            if any(value for exponent, value in difference.items() if exponent < 2):
                raise ArithmeticError((kind, a, b, difference))
            checked += 1
    print(f"{kind}: {len(rows)} weight-four terms, {checked} exact Laurent identities")


if __name__ == "__main__":
    for prototype, d in (("jordan", 1), ("mixed", 1), ("quadratic", 2)):
        verify(prototype, d)
