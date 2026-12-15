"""Exact checks for parameter-reflection.zh.md and reflection-five.zh.md.
Python 3.10+, standard library only. Run with assertions enabled.
"""
from fractions import Fraction as F
from functools import cache
from itertools import combinations, count
from math import comb, gcd, lcm, prod


@cache
def factors(n):
    assert n >= 1
    answer = []
    p = 2
    while p*p <= n:
        while n % p == 0:
            answer.append(p)
            n //= p
        p += 1
    if n > 1:
        answer.append(n)
    return tuple(answer)


def omega(n):
    return len(factors(n))


def e(n):
    return max(0, omega(n)-1)


def matrix(rows):
    return [[2**(e(gcd(x, a))+e(gcd(y, b))) - 1 for a, b in rows]
            for x, y in rows]


def dot(v, w):
    return sum(x*y for x, y in zip(v, w, strict=True))


def rank(m):
    a = [list(map(F, row)) for row in m]
    k = 0
    for j in range(len(a[0])):
        i = next((i for i in range(k, len(a)) if a[i][j]), None)
        if i is None:
            continue
        a[k], a[i] = a[i], a[k]
        for i in range(k+1, len(a)):
            r = a[i][j] / a[k][j]
            a[i] = [x-r*y for x, y in zip(a[i], a[k], strict=True)]
        k += 1
    return k


def check_fixed_sum(N, labels, extras, expected_sum):
    assert all(omega(p) == 1 for p in labels)
    b = prod(labels)
    coeff = {b: 1, **{b//p: -1 for p in labels}, **extras}
    rows = [(x, N-x) for x in coeff]
    w = list(coeff.values())
    assert all(2 <= omega(x) <= 5 and omega(y) == 1 for x, y in rows)
    assert all(len(set(factors(x))) == omega(x) for x, y in rows)
    B = matrix(rows)
    assert all(dot(row, w) == 0 for row in B)
    assert rank(B) == len(rows)-1
    project = lambda v: [F(dot(w, v), dot(w, w))*u for u in w]
    ms = [omega(x)+omega(y)-1 for x, y in rows]
    g = [F(2+(-1)**(m-1), 3) for m in ms]
    correction = [6*comb(m, 5) for m in ms]
    result = project(g)
    assert any(result) and result == project(correction)
    assert sum(result) == expected_sum
    assert not any(project([m*2**(m-1) for m in ms]))
    for j in range(2, max(ms)+1, 2):
        assert dot(w, [comb(m, j) for m in ms]) == 0
    print(f"N={N}, rows={len(rows)}, rank={len(rows)-1}, "
          f"projection=({F(dot(w, g), dot(w, w))})w, sum={sum(result)}")


def check_witnesses():
    a, b, c, d, e0 = p = (5, 11, 3, 7, 13)
    check_fixed_sum(22556, p, {a*b*c: 2, a*b*d: 2, a*b*e0: 2,
                                c*d*e0: 2, a*b: -4}, 0)
    a, b, c, d, e0 = p = (11, 3, 7, 5, 131)
    check_fixed_sum(178834, p, {a*b*c: 2, a*d*e0: 2, b*d: 2, b*e0: 2,
                                c*d: 2, c*e0: 2}, F(8, 5))
    p = (7, 17, 19, 29, 43)
    check_fixed_sum(29248050, p, {x*y: 2 for x, y in combinations(p, 2)},
                    F(48, 23))


def check_modular():
    # The ith word on each side uses its own seven primes.
    primes = []
    for p in count(121, 30):
        if omega(p) == 1:
            primes.append(p)
        if len(primes) == 42:
            break

    def label(i, word):
        return 1 if not word else primes[7*i+word-1]

    rows, w, coeff = [], [], {}
    for mask in range(512):
        if mask.bit_count() <= 1:
            continue
        r = [(mask >> (3*i)) & 7 for i in range(3)]
        s = [sum(((r[i] >> j) & 1) << i for i in range(3)) for j in range(3)]
        x = prod(label(i, r[i]) for i in range(3))
        y = prod(label(i+3, s[i]) for i in range(3))
        rows.append((x, y))
        w.append((-1)**mask.bit_count())
        m = omega(x)+omega(y)-1
        coeff[m] = coeff.get(m, 0)+w[-1]
        assert (x+y) % 30 == 2 and m >= 2
    assert len(rows) == len(set(x for x, y in rows)) == len(set(y for x, y in rows)) == 502
    assert all(dot(row, w) == 0 for row in matrix(rows))
    assert coeff == {2: 18, 3: -15, 4: 6, 5: -1}
    P = lambda z: sum(v*z**m for m, v in coeff.items())
    for t in range(-5, 6):
        assert P(1+t)+P(1-t)-2*P(1) == 2*t*t*(t*t-1)
    print("502 rows, all sums 2 mod 30, B w = 0, defect at t=2 is 24")


def check_small_lines():
    def usable(n):
        f = factors(n)
        return len(f) % 2 == 0 or len(set(f)) < len(f)

    nums = [x for x in range(4, 91) if omega(x) >= 2]
    available = {x: [d for d in range(2, x+1) if x % d == 0 and usable(d)] for x in nums}
    tested = 0
    for a in range(1, 8):
        for b in range(1, 8):
            if gcd(a, b) != 1:
                continue
            for x in nums:
                for y in nums:
                    X, Y = a*x, b*y
                    if X > Y:
                        continue
                    # M >= X rules out downward steps on a difference line.
                    # For sums, M >= Y or E > X suffices for triangularity.
                    def ok(d, e0):
                        D, E = a*d, b*e0
                        M = lcm(D, E)
                        return M >= X and (M >= Y or E > X)
                    assert any(ok(d, e0) for d in available[x] for e0 in available[y])
                    tested += 1
    print(f"{tested} finite weighted elimination checks")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O to enable checks.")
    check_witnesses()
    check_modular()
    check_small_lines()
