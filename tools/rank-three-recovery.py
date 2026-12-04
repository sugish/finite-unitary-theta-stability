"""Rank-three entry point for the second-boundary recovery calculator."""

from functools import partial
from pathlib import Path
from runpy import run_path


shared = run_path(str(Path(__file__).with_name("second-boundary-recovery.py")))
prime_power = shared["prime_power"]
parse_profile = shared["parse_profile"]
recovery = shared["recovery"]
main = partial(shared["main"], fixed_rank=3)


if __name__ == "__main__":
    main()
