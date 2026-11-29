"""Conjugacy types and signless Weil columns in inverse-orbit coordinates."""

from functools import cache


def orbit_degrees(bound):
    # The number of points fixed by x -> x^((-2)^d) in the cyclic group
    # of odd-order roots of unity is |(-2)^d - 1|.
    degrees = []
    for d in range(1, bound + 1):
        fixed = abs((-2) ** d - 1)
        proper = sum(e for e in degrees if d % e == 0)
        count, remainder = divmod(fixed - proper, d)
        assert not remainder
        degrees.extend([d] * count)
    return degrees


@cache
def partitions(n, max_part):
    if not n:
        return ((),)
    return tuple((i,) + tail for i in range(1, min(n, max_part) + 1)
                 for tail in partitions(n - i, i))


def class_types(degrees, bound):
    types = [[] for _ in range(bound + 1)]

    def extend(first, weight, parts):
        types[weight].append(parts)
        for orbit in range(first, len(degrees)):
            degree = degrees[orbit]
            if weight + degree > bound:
                break
            for size in range(1, (bound - weight) // degree + 1):
                for partition in partitions(size, size):
                    extend(orbit + 1, weight + degree * size,
                           parts + ((orbit, partition),))

    extend(0, 0, ())
    return types


def kernel_rows(types, sources, degrees):
    # Label source coordinates by the inverse orbit; this fixed permutation
    # of the source classes does not affect either lattice index.
    @cache
    def contribution(orbit, partition):
        return [degrees[orbit] * sum(min(a, b) for a in partition
                                      for b in source.get(orbit, ()))
                for source in sources]

    rows = []
    for parts in types:
        fixed = [0] * len(sources)
        for orbit, partition in parts:
            fixed = [a + b for a, b in zip(fixed, contribution(orbit, partition))]
        rows.append(tuple((-2) ** d for d in fixed))
    return list(dict.fromkeys(rows))
