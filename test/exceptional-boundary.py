"""Check the exceptional boundary quotients using Python 3.10+ and integers."""

import argparse
import json
import sys
from collections import Counter
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools"))
from weil_columns import class_types, kernel_rows, orbit_degrees


def require(condition, message):
    if not condition:
        raise ValueError(message)


def stable_basis(sparse, size):
    require(len(sparse) == size, "wrong number of stable basis vectors")
    rows = []
    for i, entries in enumerate(sparse):
        row = [0] * size
        for j, value in entries:
            require(i <= j < size and row[j] == 0 and value != 0, "invalid sparse entry")
            row[j] = value
        require(row[i] > 0, "stable basis must be upper triangular with positive diagonal")
        rows.append(row)
    return rows


def coordinates(vector, basis):
    """Solve z * basis = vector over Z, verifying every division."""
    rest = list(vector)
    result = []
    for i, row in enumerate(basis):
        q, remainder = divmod(rest[i], row[i])
        require(remainder == 0, "row outside the proposed integer lattice")
        result.append(q)
        if q:
            for j in range(i, len(row)):
                rest[j] -= q * row[j]
    require(not any(rest), "coordinates do not reconstruct the row")
    return result


def centralizer_order(type_parts, degrees):
    """Wall's unitary centralizer order (proof.md, 'Recovery of one source class')."""
    order = 1
    for orbit, partition in type_parts:
        q = (-2) ** degrees[orbit]
        exponent = sum(min(i, j) for i in partition for j in partition)
        # Clear the powers of q in the factors (1 - q^(-k)).
        for multiplicity in Counter(partition).values():
            for k in range(1, multiplicity + 1):
                exponent -= k
                order *= q**k - 1
        require(exponent >= 0, "negative centralizer exponent")
        order *= q**exponent
    return abs(order)


def check_class_indicators(rank, types, degrees, basis, detector, modulus):
    """Test every positively normalized class indicator in stable coordinates."""
    residue = (-1)**(rank - 1) % modulus
    mass = Fraction(0)
    for i, type_parts in enumerate(types):
        centralizer = centralizer_order(type_parts, degrees)
        mass += Fraction(1, centralizer)
        indicator = [0] * len(types)
        indicator[i] = centralizer
        z = coordinates(indicator, basis)
        value = sum(a*b for a, b in zip(z, detector))
        require(value % modulus == residue, f"unexpected detector for source class {i}")
    require(mass == 1, "centralizers fail the class equation")
    print(f"  normalized class indicators: {len(types)}/{len(types)} "
          f"have residue {residue} (mod {modulus}); class equation verified")


def detector_kernel(f, modulus):
    """A basis in stable coordinates, given a unit in the last position of f."""
    size = len(f)
    inverse = pow(f[-1], -1, modulus)
    basis = []
    for i in range(size):
        row = [0] * size
        row[i] = 1
        row[-1] = (-f[i] * inverse) % modulus if i + 1 < size else modulus
        basis.append(row)
    return basis


def scaled_inverse(matrix):
    """Compute det(M) and adj(M) by fraction-free elimination on [M | I]."""
    n = len(matrix)
    work = [row[:] + [int(i == j) for j in range(n)] for i, row in enumerate(matrix)]
    last = 1
    sign = 1
    for k in range(n):
        pivot_row = next((i for i in range(k, n) if work[i][k]), None)
        require(pivot_row is not None, "singular selected minor")
        if pivot_row != k:
            work[k], work[pivot_row] = work[pivot_row], work[k]
            sign = -sign
        pivot = work[k][k]
        for i in range(n):
            if i == k:
                continue
            factor = work[i][k]
            work[i] = [(pivot * a - factor * b) // last
                       for a, b in zip(work[i], work[k])]
        last = pivot
    determinant = sign * last
    adj = [[sign * x for x in row[n:]] for row in work]
    # Verify the resulting integer combinations against the original rows.
    columns = list(zip(*matrix))
    for i, row in enumerate(adj):
        for j, col in enumerate(columns):
            expected = determinant if i == j else 0
            require(sum(a*b for a, b in zip(row, col)) == expected, "bad scaled inverse")
    return determinant, adj


def bezout(a, b):
    """Return the positive gcd and its two signed coefficients."""
    m, n = abs(a), abs(b)
    x, y, u, v = 1, 0, 0, 1
    while n:
        q, rem = divmod(m, n)
        m, n = n, rem
        x, u = u, x - q*u
        y, v = v, y - q*v
    return m, (x if a >= 0 else -x), (y if b >= 0 else -y)


def certify_generation(original_coordinates, selections):
    """Produce and verify each proposed basis row as an integer combination."""
    size = len(original_coordinates[0])
    gcd = 0
    weights = []
    pieces = []
    for indices in selections:
        require(len(indices) == len(set(indices)) == size, "minor size or repeated index")
        require(all(0 <= j < len(original_coordinates) for j in indices), "invalid row index")
        scale, adj = scaled_inverse([original_coordinates[j] for j in indices])
        gcd, u, v = bezout(gcd, scale)
        weights = [u * w for w in weights] + [v]
        pieces.append((indices, adj))
    require(gcd == 1, "selected rows do not certify generation")
    for i in range(size):
        coeff = {}
        for weight, (indices, adj) in zip(weights, pieces):
            for j, entry in zip(indices, adj[i]):
                coeff[j] = coeff.get(j, 0) + weight * entry
        actual = [0] * size
        for j, multiplier in coeff.items():
            if multiplier:
                for k, value in enumerate(original_coordinates[j]):
                    actual[k] += multiplier * value
        require(actual == [int(i == k) for k in range(size)], "bad integral basis witness")


def check(rank, certificate):
    endpoint = 2*rank - 1
    degrees = orbit_degrees(endpoint)
    types = class_types(degrees, endpoint)
    sources = [dict(t) for t in types[rank]]
    small = [t for layer in types[:rank+1] for t in layer]
    stable = kernel_rows(small, sources, degrees)
    boundary = kernel_rows(types[endpoint], sources, degrees)
    h = stable_basis(certificate["stable_basis"], len(sources))
    small_z = [coordinates(c, h) for c in stable]
    certify_generation(small_z, certificate["stable_minors"])

    f = certificate["detector"]
    d = certificate["modulus"]
    require(len(f) == len(sources) and d == {3: 6, 4: 12}[rank], "wrong detector parameters")
    k = detector_kernel(f, d)
    boundary_z = [coordinates(c, h) for c in boundary]
    require(all(sum(a*b for a, b in zip(z, f)) % d == 0 for z in boundary_z),
            "boundary column has nonzero detection")
    boundary_kernel = [coordinates(z, k) for z in boundary_z]
    certify_generation(boundary_kernel, certificate["boundary_minors"])

    g, long_block = kernel_rows([((0, (rank-1,)),), ((0, (endpoint,)),)], sources, degrees)
    row = types[rank].index(((0, (rank,)),))
    spike = (-2)**(rank-1) - (-2)**rank
    require(all(a - b == (spike if i == row else 0)
                for i, (a, b) in enumerate(zip(g, long_block))), "wrong single-class example")
    z = coordinates(g, h)
    value = sum(a*b for a, b in zip(z, f))
    require(value % d == 1, "the specified generator does not map to one")
    two_part = d // 3
    print(f"r={rank}: {len(sources)} classes, {len(stable)}/{len(boundary)} distinct stable/boundary "
          f"generating rows; both integer spans verified")
    print(f"  boundary rows in detector kernel: {len(types[endpoint])}/{len(types[endpoint])} "
          f"before deduplication; Q = Z/{d}")
    print(f"  g - long block = {spike} times the single-class indicator; "
          f"detector(g) = {value} = 1 (mod {d}); "
          f"2-primary generator 3g maps to {3*value % two_part} (mod {two_part})")
    check_class_indicators(rank, types[rank], degrees, h, f, d)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ranks", nargs="*", type=int, metavar="R")
    args = parser.parse_args()
    certificates = json.loads((HERE / "exceptional-boundary.json").read_text(encoding="utf-8"))
    for r in args.ranks or (3, 4):
        if r not in (3, 4):
            parser.error("rank must be 3 or 4")
        check(r, certificates[str(r)])
