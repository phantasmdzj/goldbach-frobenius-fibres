"""Exact finite checks for the affine-rectangle and moving-signs notes.

Run with Python 3.10 or later, without -O. No third-party packages are needed.
These checks concern the finite identities only, not the infinite construction.
"""
from collections import Counter
from itertools import combinations, product
from math import gcd, prod


def legendre(a, p):
    value = pow(a % p, (p - 1) // 2, p)
    return -1 if value == p - 1 else value


def jacobi_pair(a, r, s):
    return legendre(a, r) * legendre(a, s)


def verify_one_period(r, s):
    q = r * s
    values = [jacobi_pair(n, r, s) for n in range(q)]
    # Extend the two zero prime values to 1 and use complete multiplicativity.
    def extended(n):
        for p in (r, s):
            while n % p == 0:
                n //= p
        return values[n % q]

    for h in range(1, q):
        total = sum(x * values[(i + h) % q] for i, x in enumerate(values))
        assert total == prod(p - 1 if h % p == 0 else -1 for p in (r, s))
    offsets = (0, r, s, r + s)
    for k in range(1, 5):
        for hs in combinations(offsets, k):
            even = all(all(c % 2 == 0 for c in Counter(h % p for h in hs).values())
                       for p in (r, s))
            assert even == (k == 4)
            total = sum(prod(values[(n + h) % q] for h in hs) for n in range(q))
            expected = prod(sum(prod(legendre(n + h, p) for h in hs)
                                for n in range(p)) for p in (r, s))
            assert total == expected
            if even:
                assert total == (r - 2) * (s - 2)
    extended_table = [0] + [extended(n) for n in range(1, 4 * q + 1)]
    for n in range(1, 2 * q):
        if gcd(n, q) == 1:
            assert extended_table[n] * extended_table[2*q - n] == values[-1]
            assert extended_table[n] == extended_table[n + 2*q]
    # Test the two possible orientations and a repeated normalized root.
    systems = [
        [(1, 0), (-1, 2*q)],
        [(1, 0), (2, 2*r), (-1, 2*q - s), (1, r + s)],
        [(1, 0), (-1, 2*q - s), (1, r + s)],
        [(2, 1), (3, 1)],
    ]
    for forms in systems:
        roots = {p: Counter((b * pow(a, -1, p)) % p for a, b in forms)
                 for p in (r, s)}
        obs = sum(prod(values[(a*n + b) % q] for a, b in forms)
                  for n in range(1, q+1))
        expected = prod(sum(prod(legendre(a*n + b, p) for a, b in forms)
                            for n in range(p)) for p in (r, s))
        assert obs == expected
        if all(not c % 2 for counts in roots.values() for c in counts.values()):
            assert obs == (jacobi_pair(prod(a for a, _ in forms), r, s)
                           * prod(p - len(roots[p]) for p in (r, s)))
        extended_total = sum(prod(extended_table[a*n + b] for a, b in forms)
                             for n in range(1, q+1))
        assert abs(obs - extended_total) <= q - prod(p - len(roots[p]) for p in (r, s))
    return q - 1


def verify_graph_moments(d):
    for low_rank in (True, False):
        W = [[(-1)**(x+y if low_rank else (x & y).bit_count())
              for y in range(d)] for x in range(d)]
        moment = sum(W[x][y]*W[x][v]*W[u][y]*W[u][v]
                     for x, u, y, v in product(range(d), repeat=4))
        gram = [[sum(W[x][y] * W[u][y] for y in range(d))
                 for u in range(d)] for x in range(d)]
        assert moment == sum(c*c for row in gram for c in row)
        assert moment == (d**4 if low_rank else d**3)


def verify_common_centre():
    # Test one level of the tree with a common set of excluded primes.
    # This finite model has no subsequent exclusions.
    negative, positive = (5, 7), (11, 19)
    excluded = (2,) + negative + positive
    centre = prod(excluded)
    half_units = prod(p - 1 for p in excluded) // 2
    counts = []
    for pair, sign in ((negative, -1), (positive, 1)):
        assert jacobi_pair(-1, *pair) == sign
        selected = {n for n in range(1, centre)
                    if gcd(n, centre) == 1 and jacobi_pair(n, *pair) == -1}
        assert len(selected) == half_units
        counts.append(sum(centre - n in selected for n in selected))
    assert counts == [0, half_units]
    print(f"Common centre {centre}, sizes {half_units} each, ordered counts {counts}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    pairs = [(5, 7), (7, 11), (11, 13), (17, 41), (19, 43)]
    shifts = sum(verify_one_period(*pair) for pair in pairs)
    for d in (2, 4, 8, 16):
        verify_graph_moments(d)
    verify_common_centre()
    print(f"OK: {shifts} shifts, {15*len(pairs)} rectangle subsets, "
          f"{4*len(pairs)} affine systems, 8 matrix moments")
