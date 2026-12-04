"""Check the weight-five Laurent correction for every fourth boundary."""

from collections import Counter
from pathlib import Path
from runpy import run_path


injection = run_path(str(Path(__file__).with_name("rank-seven-third-marks.py")))["injection_polynomial"]


def moment(i, j, s, t):
    result = Counter()
    for a, b, sign in ((s, t, 1), (t, s, -1)):
        first = injection((1,)*i, (1,)*a, 1)
        second = injection((1,)*j, (1,)*b, 1)
        for k, x in first.items():
            for h, y in second.items():
                result[k+h] += sign*x*y
    return result


def check():
    for i, j in ((2, 1), (3, 1), (3, 2), (4, 1)):
        first = moment(i, j, 3, 2)
        second = moment(i, j, 4, 1)
        for k in range(-1, 3):
            value = first[k+1] - first[k] - second[k+1] - 2*second[k]
            if value != int((i,j,k) == (2,1,0)):
                raise ArithmeticError((i, j, k, value))
    print("Four alternating injection moments agree over Z[X,X^-1] through degree two.")


if __name__ == "__main__":
    check()
