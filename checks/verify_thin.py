"""Recheck the published finite witness with exact integer polynomial products.
Does not import the constructor. Run with Python 3.10+.
"""
from math import isqrt
from pathlib import Path

LIMIT = 1_000_000
WIDTH = LIMIT // 2
CAP = 3
FILE = Path(__file__).with_name("primes-1000000-cap3.txt")


def primes():
    small = []
    for d in range(3, isqrt(LIMIT)+1, 2):
        if all(d % p for p in small):
            small.append(d)
    return {n for n in range(3, LIMIT+1, 2)
            if all(n % p for p in small if p*p <= n)}


def spectrum(numbers):
    # A prime 2*i+1 contributes the coefficient of t^i. Three bytes per
    # coefficient exceed the largest possible representation count.
    if len(numbers) >= 1 << 24:
        raise ValueError("insufficient spacing for the packed coefficients")
    a = bytearray(3*WIDTH)
    for p in numbers:
        a[3*(p//2)] = 1
    b = bytearray(3*WIDTH)
    b[::3] = a[::3][::-1]
    u, v = int.from_bytes(a, "little"), int.from_bytes(b, "little")
    for product in (u*u, u*v):
        digits = product.to_bytes(3*(2*WIDTH-1), "little")
        yield bytes(min(CAP, digits[i]+(digits[i+1] << 8)+(digits[i+2] << 16))
                    for i in range(0, len(digits), 3))


def main():
    full = primes()
    subset = list(map(int, FILE.read_text(encoding="ascii").split()))
    if subset != sorted(set(subset)) or not set(subset) <= full:
        raise ValueError("expected increasing odd primes in range")
    print(len(full), "odd primes and", len(subset), "retained", flush=True)
    for name, a, b in zip(("sum", "difference"), spectrum(full), spectrum(subset), strict=True):
        if a != b:
            raise ValueError(f"coefficient mismatch for {name}")
        print(name, "counts 0, 1, 2, >=3:", [a.count(v) for v in range(CAP+1)], flush=True)


if __name__ == "__main__":
    main()
