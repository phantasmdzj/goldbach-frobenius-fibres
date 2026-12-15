"""Finite identities accompanying projection-rule, mean-boxes and reflection-test.
Use Python 3.10+ with assertions enabled. No third-party modules.
"""
from fractions import Fraction as F
from itertools import combinations, product
from math import prod

from affine_transfer import distinguish, minimum_tests, positions


def check_table():
    tested = 0
    for m in (2, 3, 4):
        space = list(product((0, 1), repeat=m))
        for k in range(1, len(space)+1):
            for rows in combinations(space, k):
                tests = minimum_tests(rows)
                width = len(tests[0][0])
                assert width <= max(1, k.bit_length()-1)
                if k == len(space):
                    assert width == m
                tested += 1
    primes = [5, 7, 11]
    forms = [(1, h) for h in [0, 77, 55, 35, 132, 112, 90, 167]]
    rows = positions(primes, forms)
    assert minimum_tests(rows[:-1]) == [((0, 1), (4,)), ((0, 2), (5,)), ((1, 2), (6,))]
    assert not minimum_tests(rows, combinations(range(3), 2))
    assert len(minimum_tests(rows)[0][0]) == 3
    assert not minimum_tests(positions(primes, [(1, 0), (-1, 385)]))
    assert distinguish(positions(primes, [(1, 0), (-1, 35)]), (2,)) == (0, 1)
    return tested


def cube_moments():
    checks = 0
    for d in (2, 4):
        z = range(d)

        def w(x, y, u):
            return (-1)**((x & y).bit_count() + (y & u).bit_count() + (u & x).bit_count())

        for a in z:
            for j in range(3):
                total = 0
                for x0, x1, y0, y1 in product(z, repeat=4):
                    def corner(x, y):
                        vec = [x, y]
                        vec.insert(j, a)
                        return w(*vec)
                    total += prod(corner(x, y) for x in (x0, x1) for y in (y0, y1))
                assert total == d**3  # d^4 times the average 1/d
        for x0, x1, y0, y1, z0, z1 in product(z, repeat=6):
            assert prod(w(x, y, u) for x in (x0, x1) for y in (y0, y1)
                        for u in (z0, z1)) == 1
            checks += 1
    return checks


def reflection():
    checks = 0
    for d in (2, 4, 8, 16):
        m = d//2
        for plus in range(m+1):
            def w(x, y):
                char = (-1)**((x % m) & (y % m)).bit_count()
                return char if x < m or y % m < plus else -char
            j = sum(w(x, y)*w((x+m) % d, y) for x, y in product(range(d), repeat=2))
            assert F(j, d*d) == F(2*plus-m, m)
            trace4 = 0
            for y, v in product(range(d), repeat=2):
                dot = sum(w(x, y)*w(x, v) for x in range(d))
                assert dot == (d if y % m == v % m else 0)
                trace4 += dot*dot
            assert F(trace4, d**4) == F(2, d)
            checks += 1
    return checks


def rectangle_sum(table, a, b):
    p, q = len(table), len(table[0])
    return sum(table[x][y]*table[(x+a) % p][y]*table[x][(y+b) % q]
               * table[(x+a) % p][(y+b) % q] for x in range(p) for y in range(q))


def difference_identity():
    p, q = 3, 5
    tables = [
        [[(3*x + 4*y + 2*x*y + j*x*x*y) % 7 - 3 for y in range(q)] for x in range(p)]
        for j in range(7)
    ]
    # Use unnormalised integer sums. Both sides have the same denominator.
    for w in tables:
        right = sum(rectangle_sum(w, a, b)**2 for a, b in product(range(p), range(q)))
        left = 0
        for t, u in product(range(p), range(q)):
            g = [[w[x][y]*w[(x+t) % p][(y+u) % q] for y in range(q)] for x in range(p)]
            left += sum(rectangle_sum(g, a, b) for a, b in product(range(p), range(q)))
        assert left == right
    return len(tables)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    print(f"OK: {check_table()} nonempty binary tables, {cube_moments()} cubes, "
          f"{reflection()} reflection matrices, {difference_identity()} difference identities")
