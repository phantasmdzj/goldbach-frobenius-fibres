"""Small examples for projection onto one or two linear forms. Python 3.10+."""
from math import isqrt


def support(primes, coeffs):
    out = {0}
    for a in coeffs:
        out = {m+a*p for p in primes for m in out}
    return out


def mask(primes, coeffs, X):
    bits = 1
    for a in coeffs:
        h = max(0, -a)*X
        nxt = 0
        for p in primes:
            nxt |= bits << (h+a*p)
        bits = nxt
    return bits


def shrink(primes, forms, X):
    target = [mask(primes, f, X) for f in forms]
    left = primes[:]
    for p in sorted(primes, key=lambda t: abs(X-2*t)):
        trial = [q for q in left if q != p]
        if all(mask(trial, f, X) == expected for f, expected in zip(forms, target)):
            left = trial
    for f in forms:
        if support(primes, f) != support(left, f):
            raise ArithmeticError("image changed")
    return left


def main():
    X = 1000
    primes = [n for n in range(3, X+1, 2) if all(n % d for d in range(3, isqrt(n)+1, 2))]
    print("odd primes", len(primes))
    for forms in ([(1, 3)], [(1, 5)], [(3, 5)], [(3, 5, 15)], [(1, 3, 5)],
                  [(1, 1), (1, -1), (1, 3, 5), (1, 3, 3)]):
        chosen = shrink(primes, forms, X)
        print(forms, "kept", len(chosen))
        if forms == [(1, 3, 5)]:
            print(chosen)
    low, high = primes[0], primes[-1]
    # For (p+q,p+r) = (s+low,s+high), list all possible first coordinates.
    for s in primes:
        options = [p for p in primes if s+low-p in primes and s+high-p in primes]
        if options != [s]:
            raise ArithmeticError("wrong extreme fibre")
    print("All first coordinates are forced in separate fibres of (p+q,p+r).")


if __name__ == "__main__":
    main()
