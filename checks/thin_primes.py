"""Construct or verify a finite prime subset for all sums and signed differences.

Python 3.10+, NumPy only for --prune. Counts are for ordered pairs.
The greedy construction here does not claim to minimize the size.
"""
import argparse
from math import isqrt
from pathlib import Path


def odd_prime_indices(X):
    a = bytearray([1]) * (X+1)
    a[:2] = b"\0\0"
    for q in range(2, isqrt(X)+1):
        if a[q]:
            a[q*q::q] = bytes((X-q*q)//q+1)
    return [p//2 for p in range(3, X+1, 2) if a[p]]


def shift(mask, h):
    return (mask << h) if h >= 0 else (mask >> -h)


def increment(levels, bits):
    """levels[t] marks counts >= t+1. Each bit of the new row is 0 or 1."""
    for j in range(len(levels)-1, 0, -1):
        levels[j] |= levels[j-1] & bits
    levels[0] |= bits


def clipped(indices, D, k):
    # p=2i+1. Sum index i+j, difference index D+i-j.
    L = 2*D+1
    word = sum(1 << i for i in indices) | sum(1 << (L+D-i) for i in indices)
    levels = [0]*k
    for i in indices:
        increment(levels, word << i)
    return levels


def construct(indices, D, target):
    L = 2*D+1
    P = sum(1 << i for i in indices)
    R = sum(1 << (D-i) for i in indices)
    S = T = 0
    levels = [0]*len(target)
    chosen = []
    # Deterministic pivots disperse the selected pairs. Verification is exact.
    seed = 189

    def pick(mask, size):
        nonlocal seed
        seed = (1664525*seed+1013904223) % 2**32
        start = (seed * size) >> 32
        part = (mask >> start) << start or mask
        return (part & -part).bit_length()-1

    def add(i):
        nonlocal S, T
        if (S >> i) & 1:
            return
        # Add (i,j) and (j,i) with old j, then (i,i) just once.
        increment(levels, (S | (T << L)) << i)
        increment(levels, (S << i) | (S << (L+D-i)))
        increment(levels, (1 << (2*i)) | (1 << (L+D)))
        S |= 1 << i
        T |= 1 << (D-i)
        chosen.append(i)

    while True:
        missing = 0
        for need, have in zip(target, levels):
            missing |= need & ~have
        if not missing:
            return sorted(chosen)
        k = pick(missing, 2*L)
        is_sum = k < L
        h = k-D if is_sum else k-L-D
        possible = P & shift(R if is_sum else P, h)
        second_in = shift(T if is_sum else S, h)
        # Prefer pairs already having one endpoint in the subset.
        candidates = (possible & (S ^ second_in)) or (possible & ~(S & second_in))
        if not candidates:
            raise ArithmeticError("there must be an unused pair")
        i = pick(candidates, D+1)
        j = k-i if is_sum else i-h
        add(i)
        add(j)


def prune(indices, D, cap):
    """Remove one vertex at a time, checking all incident pairs in both orders."""
    import numpy as np

    nums = np.array(indices, dtype=np.int64)
    sums = np.zeros(2*D+1, dtype=np.int64)
    diffs = np.zeros_like(sums)
    for i in nums:
        sums[i+nums] += 1
        diffs[D+i-nums] += 1

    for i in sorted(indices, key=lambda j: abs(D+1-(2*j+1))):
        z = nums[nums != i]
        # On deletion, positive loss is allowed only if >= cap will remain.
        if sums[2*i] <= cap or diffs[D] <= cap or (sums[z+i] < cap+2).any():
            continue
        # At i-j we lose (i,j), and also (2*i-j,i) when 2*i-j belongs to z.
        # Negated differences have identical multiplicities.
        if (diffs[D+i-z] < cap+1+np.isin(2*i-z, z)).any():
            continue
        sums[2*i] -= 1
        sums[i+z] -= 2
        diffs[D] -= 1
        diffs[D+i-z] -= 1
        diffs[D+z-i] -= 1
        nums = z
    return nums.tolist()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit", type=int, default=100000)
    parser.add_argument("--cap", type=int, default=3)
    parser.add_argument("--prune", action="store_true", help="remove redundant primes (needs NumPy)")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--write", type=Path, help="write a new file of primes")
    mode.add_argument("--verify", type=Path, help="check a file of primes")
    args = parser.parse_args()
    if args.verify and args.prune:
        parser.error("--prune is only available when constructing a subset")
    X, cap = args.limit, args.cap
    if X < 3 or cap < 1:
        parser.error("need limit >= 3 and cap >= 1")
    D = (X-1)//2
    all_indices = odd_prime_indices(X)
    target = clipped(all_indices, D, cap)
    if args.verify:
        numbers = list(map(int, args.verify.read_text(encoding="ascii").split()))
    else:
        chosen = construct(all_indices, D, target)
        if args.prune:
            print(f"before pruning: {len(chosen)}", flush=True)
            chosen = prune(chosen, D, cap)
        numbers = [2*i+1 for i in chosen]
    if len(set(numbers)) != len(numbers) or not set(numbers) <= {2*i+1 for i in all_indices}:
        raise ValueError("not a subset of the odd primes in range")
    selected = [p//2 for p in numbers]
    result = clipped(selected, D, cap)
    if result != target:
        raise ValueError("clipped representation counts differ")
    print(f"X={X}, cap={cap}, odd primes={len(all_indices)}, kept={len(numbers)}")
    mask = (1 << (2*D+1))-1
    for h, bits in enumerate(target, 1):
        print(f">={h}: sums={(bits & mask).bit_count()}, signed differences={(bits >> (2*D+1)).bit_count()}")
    print("All clipped counts agree.")
    if args.write:
        with args.write.open("x", encoding="ascii", newline="\n") as out:
            out.writelines(f"{p}\n" for p in numbers)


if __name__ == "__main__":
    main()
