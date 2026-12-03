"""Check the rank-three Hall lift and both detectors. Run with Python 3.10+."""

from functools import cache
from math import prod
from pathlib import Path
from runpy import run_path


shared = run_path(str(Path(__file__).with_name("all-q-boundary.py")))


@cache
def local_injections(domain, ambient, X):
    """Injection count for two nilpotent partitions, evaluated at signed X."""
    count = 1
    # Choose independent images of the socle vectors. Earlier (longer)
    # blocks already contribute 'chosen' independent vectors.
    for chosen, length in enumerate(sorted(domain, reverse=True)):
        socle_dimension = sum(n >= length for n in ambient)
        if socle_dimension <= chosen:
            return 0
        lift_dimension = sum(min(length - 1, n) for n in ambient)
        count *= (X**socle_dimension - X**chosen) * X**lift_dimension
    return count


def check(q):
    degrees = shared["orbit_degrees"](q, 5)
    levels = shared["class_types"](degrees, 5)
    sources = levels[3]
    nonscalars = [t for t in levels[2] if len(t) == 1 or t[0] != t[1]]
    require = shared["require"]
    require(len(nonscalars) == q*(q+1), "incorrect nonscalar type count")
    alpha = 0  # All choices are equivalent under permutations of scalar labels.
    X = -q

    @cache
    def injection(domain, ambient):
        return prod(local_injections(tuple(k for i, k in domain if i == orbit),
                                     tuple(k for i, k in ambient if i == orbit),
                                     (-q)**degrees[orbit])
                    for orbit in {i for i, _ in domain})

    def add_block(t, length):
        return tuple(sorted(t + ((alpha, length),)))

    for source in sources:
        # Enumerate quotients by a simple submodule at alpha. Lines of
        # exact height j-1 shorten one block of size j.
        sizes = [k for i, k in source if i == alpha]
        quotients = []
        for j in set(sizes):
            at_least = sum(k >= j for k in sizes)
            higher = sum(k > j for k in sizes)
            lines = (X**at_least - X**higher) // (X-1)
            quotient = list(source)
            quotient.remove((alpha, j))
            if j > 1:
                quotient.append((alpha, j-1))
            quotients.append((lines, tuple(sorted(quotient))))

        transferred = {}
        for sigma in [()] + levels[1] + nonscalars:
            # Left route: signed Hall sum over the actual quotient types.
            lhs = q*(X-1)*sum(lines*injection(sigma, quotient)
                               for lines, quotient in quotients)
            overlap = [block for block in sigma if block[0] == alpha]
            split = add_block(sigma, 1)
            if overlap:
                # Right route: the split and indecomposable extensions.
                require(len(overlap) == 1, "unexpected scalar double")
                rest = list(sigma)
                rest.remove(overlap[0])
                joined = add_block(tuple(rest), overlap[0][1] + 1)
                rhs = (q+1)*injection(joined, source) - injection(split, source)
            else:
                rhs = q*injection(split, source)
            require(lhs == rhs, f"q={q}: transfer fails on {sigma}, {source}")
            transferred[sigma] = rhs
        lifted_lhs = ((q*q-1)*transferred[()]
                      - sum(transferred[t] for t in levels[1]))
        require(lifted_lhs == sum(transferred[t] for t in nonscalars),
                f"q={q}: lifted relation fails on source {source}")

    # Evaluate M_3 and both lower means from actual Weil-column entries.
    column = shared["column_function"](q, degrees, sources)
    class_sizes = []
    group_order = q**3 * (q+1) * (q*q-1) * (q**3+1)
    for source in sources:
        size, remainder = divmod(group_order, shared["centralizer"](q, degrees, source))
        require(remainder == 0, "nonintegral class size")
        class_sizes.append(size)
    require(sum(class_sizes) == group_order, "rank-three class equation failed")

    scalars = [i for i, d in enumerate(degrees) if d == 1]
    source_index = {s: k for k, s in enumerate(sources)}
    regular = [source_index[((i, 3),)] for i in scalars]
    # Take alpha as the identity label for the embedded identity plane.
    planes = [source_index[tuple(sorted(((i, 1), (alpha, 1), (alpha, 1))))]
              for i in scalars]
    for targets, expected in [(levels[2], 1), (levels[5], 0)]:
        for h in targets:
            values = column(h)
            mean, rem = divmod(sum(v*k for v, k in zip(values, class_sizes)), group_order)
            require(rem == 0, "nonintegral rank-three mean")
            # q+1 = 1 mod q, so its inverse in the first detector is one.
            require((mean - sum(values[i] for i in regular) - expected) % q == 0,
                    f"q={q}: defining-characteristic detector fails for {h}")
            smaller, rem = divmod(sum(values[i] for i in planes), q+1)
            require(rem == 0, "nonintegral mean on the embedded rank-one group")
            require((mean - smaller - expected) % (q*q-1) == 0,
                    f"q={q}: difference of means fails for {h}")
    print(f"q={q}: transfer on {len(sources)} source classes, both detectors on "
          f"{len(levels[2])} weight-two and {len(levels[5])} weight-five columns")


if __name__ == "__main__":
    for field_size in (2, 3, 4, 5):
        check(field_size)
