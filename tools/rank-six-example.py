"""Recompute the finite U_6(2) to U_10(2) example using PARI/GP."""

import argparse
from pathlib import Path
from shutil import which
import subprocess
from tempfile import TemporaryDirectory

from weil_columns import class_types, kernel_rows, orbit_degrees


def write_columns(path, rows):
    # GP reads each line as a column vector in the same source-class order.
    with path.open("w", encoding="ascii") as output:
        for row in rows:
            output.write("[" + ",".join(map(str, row)) + "]\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp", default="gp", help="PARI/GP executable")
    args = parser.parse_args()
    executable = which(args.gp)
    if executable is None:
        parser.error("install PARI/GP or pass its executable via --gp")
    gp = Path(executable).resolve()
    program = Path(__file__).with_suffix(".gp").resolve()

    degrees = orbit_degrees(10)
    classes = class_types(degrees, 10)
    sources = [dict(parts) for parts in classes[6]]
    stable = kernel_rows([t for layer in classes[:7] for t in layer], sources, degrees)
    target = kernel_rows(classes[10], sources, degrees)
    print(f"{len(sources)} source classes, {len(classes[10])} target classes, "
          f"{len(target)} distinct target columns", flush=True)
    with TemporaryDirectory() as directory:
        root = Path(directory)
        write_columns(root / "stable.txt", stable)
        write_columns(root / "target.txt", target)
        run = subprocess.run([str(gp), "-q", "-f", "-s", "600M", str(program)],
                             cwd=root, stdin=subprocess.DEVNULL,
                             stdout=subprocess.PIPE, text=True)
    print(run.stdout, end="")
    run.check_returncode()
    if "nonunit Smith factors = [3, 6, 6]" not in run.stdout.splitlines():
        raise RuntimeError("the rank-six Smith check did not produce its expected result")


if __name__ == "__main__":
    main()
