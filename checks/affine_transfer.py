"""Find a projection that singles out one affine form, using only the standard library.

Examples (Python 3.10+)
    python checks/affine_transfer.py --primes 5 7 11 --shifts 0 77 55 35 132 112 90
    python checks/affine_transfer.py --primes 5 7 11 --form 1 0 --form -1 385
"""
import argparse
from itertools import combinations
from math import gcd, isqrt, prod


def is_odd_prime(p):
    # Intended for small example moduli.
    return p >= 3 and p % 2 and all(p % t for t in range(3, isqrt(p)+1, 2))


def positions(primes, forms):
    """Return the CRT coordinates b/a for each input pair (a,b)."""
    if not primes or len(set(primes)) != len(primes) or not all(map(is_odd_prime, primes)):
        raise ValueError("Provide distinct odd primes.")
    if not forms or any(gcd(a, prod(primes)) != 1 for a, _ in forms):
        raise ValueError("Provide at least one form. All slopes must be units modulo q.")
    return [tuple(b * pow(a, -1, p) % p for p in primes) for a, b in forms]


def distinguish(rows, columns):
    """Indices singled out by these columns. Rows and columns are zero-based."""
    groups = {}
    for i, row in enumerate(rows):
        key = tuple(row[j] for j in columns)
        groups.setdefault(key, []).append(i)
    return tuple(group[0] for group in groups.values() if len(group) == 1)


def minimum_tests(rows, allowed=None):
    """Return all shortest nonempty distinguishing tests from a given family."""
    if not rows or not rows[0] or any(len(r) != len(rows[0]) for r in rows):
        raise ValueError("A nonempty rectangular table is required.")
    width = len(rows[0])
    if allowed is not None:
        allowed = {tuple(sorted(set(s))) for s in allowed}
        if any(not s or min(s) < 0 or max(s) >= width for s in allowed):
            raise ValueError("Invalid columns in test family.")
    for size in range(1, width+1):
        candidates = (combinations(range(width), size) if allowed is None
                      else sorted(s for s in allowed if len(s) == size))
        result = [(s, unique) for s in candidates if (unique := distinguish(rows, s))]
        if result:
            return result
    return []


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--primes", type=int, nargs="+", required=True)
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--shifts", type=int, nargs="+")
    inputs.add_argument("--form", type=int, nargs=2, action="append", metavar=("A", "B"))
    args = parser.parse_args()
    forms = args.form or [(1, h) for h in args.shifts]
    try:
        rows = positions(args.primes, forms)
    except ValueError as exc:
        parser.error(str(exc))
    q = prod(args.primes)
    print(f"q = {q}    columns = {args.primes}")
    groups = {}
    for i, ((a, b), row) in enumerate(zip(forms, rows), 1):
        print(f"  #{i}: {a}*n{b:+}  ->  {row}")
        groups.setdefault(row, []).append(i)
    for group in groups.values():
        if len(group) > 1:
            print(f"Coincident rows: {group}. Merge their factors for the label calculation.")
    tests = minimum_tests(rows)
    if not tests:
        print("No individual row can be isolated. Inspect the merged kernels.")
        return
    width = len(tests[0][0])
    print(f"Minimum coordinate count = {width}    corners = {2**width}")
    for cols, unique in tests:
        primes = [args.primes[i] for i in cols]
        print(f"  primes {primes}, steps {[q//p for p in primes]}, "
              f"isolated rows {[i+1 for i in unique]}")
    print("Combinatorial test only. Check the weight hypotheses and the box average separately.")


if __name__ == "__main__":
    main()
