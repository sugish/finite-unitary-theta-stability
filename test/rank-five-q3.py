"""Check L_{5,10}(3) / L_{5,9}(3) from the Weil columns (Python 3.10+)."""

from itertools import chain, groupby
from math import prod
from pathlib import Path
from runpy import run_path


arithmetic = run_path(str(Path(__file__).with_name("all-q-boundary.py")))


def representatives(targets, degrees, fixed, source_rank):
    """Group equal columns up to the allowed permutations of source coordinates."""
    found = {}
    for target in targets:
        profile = []
        for orbit, parts in groupby(target, key=lambda part: part[0]):
            d = degrees[orbit]
            if d > source_rank:
                continue
            # Larger block sizes have identical minima against every source
            # block on this orbit. Keep separate parts even after truncation.
            sizes = tuple(min(k, source_rank // d) for _, k in parts)
            profile.append((d, orbit if orbit in fixed else -1, sizes))
        found.setdefault(tuple(sorted(profile)), target)
    return found.values()


def verify_quotient(q, r, expected_index):
    """The sample uses one orbit of each of the lengths r-1 and r."""
    degrees = arithmetic["orbit_degrees"](q, 2*r)
    levels = arithmetic["class_types"](degrees, 2*r)
    column = arithmetic["column_function"](q, degrees, levels[r])
    basis = arithmetic["integer_row_basis"]
    relative = arithmetic["relative_matrix"]
    coordinates = arithmetic["coordinates"]
    require = arithmetic["require"]
    simple_r = degrees.index(r)
    simple_d = degrees.index(r-1)

    def pad(target, weight):
        gap = weight - sum(degrees[o]*k for o, k in target)
        return target + ((degrees.index(gap), 1),)

    small = list(chain.from_iterable(levels[:r+1]))
    stable = basis(map(column, small))
    # Candidate bases come from genuine boundary and endpoint columns.
    # Their completeness is checked below on the full two target layers.
    n = 2*r-1
    boundary_types = [pad(t, n) for t in chain.from_iterable(levels[:r-1])]
    boundary_types += [t + ((simple_r, 1),) for t in levels[r-1]]
    boundary_types += [t + ((simple_d, 1),) for t in levels[r]]
    boundary_types += [t + ((simple_d, 2),) for t in levels[1]]
    endpoint_types = [pad(t, 2*r) for t in chain.from_iterable(levels[:r])]
    endpoint_types += [t + ((simple_r, 1),) for t in levels[r]]
    endpoint_types.append(((simple_r, 2),))

    def sample_basis(targets, weight):
        missing = {tuple(sorted(t)) for t in targets}
        missing.difference_update(levels[weight])
        require(not missing, f"sample contains types outside target rank {weight}")
        return basis(map(column, targets))

    boundary = sample_basis(boundary_types, n)
    endpoint = sample_basis(endpoint_types, 2*r)
    relative(stable, endpoint)
    relative(endpoint, stable)

    for weight, rows, fixed in ((n, boundary, {simple_d, simple_r}),
                                (2*r, stable, set())):
        # The low-weight span is invariant under all equal-degree label
        # permutations. The boundary sample is invariant when its two
        # distinguished labels are fixed: the padding orbits are invisible.
        reps = representatives(levels[weight], degrees, fixed, r)
        for target in reps:
            require(coordinates(column(target), rows) is not None,
                    f"target outside candidate lattice at weight {weight}: {target}")
        print(f"rank {weight}: {len(levels[weight])} target types, "
              f"{len(reps)} representative membership checks", flush=True)

    matrix = relative(boundary, endpoint)
    require(all(not any(row[:i]) for i, row in enumerate(matrix)), "nontriangular")
    index = abs(prod(row[i] for i, row in enumerate(matrix)))
    require(index == expected_index, f"unexpected relative index {index}")
    x = column(levels[r-1][0])
    require(coordinates([index*a for a in x], boundary) is not None,
            "index fails to annihilate the proposed generator")
    for prime in arithmetic["prime_divisors"](index):
        require(coordinates([(index//prime)*a for a in x], boundary) is None,
                f"the proposed generator misses a factor {prime}")
    print(f"U_{r}({q}): {len(levels[r])} source types, relative index {index}, "
          f"a rank-{r-1} column has order {index}; quotient Z/{index}")


if __name__ == "__main__":
    verify_quotient(3, 5, 8)
