"""Compute finite examples at the two exceptional ranks (Python 3.10+).

The shared verifier constructs both lattices from actual target columns and
checks the full target layers by equal-degree orbit permutations. It compares
the computed index to the proposed value and verifies in integer coordinates
that a column generates the quotient, at every prime dividing the index.
"""

from pathlib import Path
from runpy import run_path


if __name__ == "__main__":
    verify = run_path(str(Path(__file__).with_name("rank-five-q3.py")))["verify_quotient"]
    for q, r in ((3, 3), (4, 3), (5, 3), (3, 4), (4, 4)):
        verify(q, r, q**(r-2)*(q*q - 1))
