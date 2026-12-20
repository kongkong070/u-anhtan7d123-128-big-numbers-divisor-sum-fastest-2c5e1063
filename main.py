"""Sum of positive divisors for up to 128 integers below 2^62.

Strategy: strip small prime factors by trial division, decide primality
with the deterministic Miller-Rabin base set proven for all n < 2^64,
and split stubborn composites with Pollard's rho using Brent's cycle
search and batched gcds. Sigma is accumulated from prime exponents in
exact integer arithmetic, so results above 2^64 stay exact.
"""
import os
import sys
from math import gcd, isqrt

# Deterministic for every n < 2^64 (well-known seven-base set).
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def small_primes(limit=1000):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * len(sieve[i * i :: i])
    return [i for i, ok in enumerate(sieve) if ok]


SMALL = small_primes()


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def pollard_brent(n):
    """Return a nontrivial factor of composite n (deterministic restarts)."""
    if n % 2 == 0:
        return 2
    c = 1
    while True:
        y, r, q, g = 2, 1, 1, 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                # Batch 256 steps per gcd; q stays reduced mod n so the
                # accumulator never grows beyond one machine-sized limb set.
                for _ in range(min(256, r - k)):
                    y = (y * y + c) % n
                    q = q * abs(x - y) % n
                g = gcd(q, n)
                k += 256
            r <<= 1
        if g == n:
            # Batch overshot: replay the last block one step at a time.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
        if g != n:
            return g
        c += 1  # this polynomial collapsed; retry with the next constant


def factor_into(n, counts):
    """Add the prime factorization of n into the dict counts."""
    if n == 1:
        return
    if is_prime(n):
        counts[n] = counts.get(n, 0) + 1
        return
    root = isqrt(n)
    if root * root == n:
        # Perfect square (root may itself be composite): factor the root
        # once and double its exponents.
        sub = {}
        factor_into(root, sub)
        for p, e in sub.items():
            counts[p] = counts.get(p, 0) + 2 * e
        return
    d = pollard_brent(n)
    factor_into(d, counts)
    factor_into(n // d, counts)


def sigma(x):
    counts = {}
    n = x
    for p in SMALL:
        if p * p > n:
            break
        while n % p == 0:
            counts[p] = counts.get(p, 0) + 1
            n //= p
    factor_into(n, counts)
    total = 1
    for p, e in counts.items():
        total *= (pow(p, e + 1) - 1) // (p - 1)
    return total


def solve(data):
    nums = [int(t) for t in data.split()]
    if not nums:
        return ""
    count, values = nums[0], nums[1:]
    cache = {}
    lines = []
    for x in values[:count]:
        if x not in cache:
            cache[x] = sigma(x)
        lines.append(str(cache[x]))
    return "\n".join(lines) + ("\n" if lines else "")


def main():
    in_dir, out_dir = "/input", "/output"
    names = []
    if os.path.isdir(in_dir):
        names = sorted(f for f in os.listdir(in_dir) if f.endswith(".in"))
    if names:
        name = names[0]
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
        os.makedirs(out_dir, exist_ok=True)
        # Clear only the children of the output dir, never the dir itself
        # (it may be a bind mount in the grader).
        for child in os.listdir(out_dir):
            path = os.path.join(out_dir, child)
            if os.path.isfile(path):
                os.remove(path)
        out_name = name[:-3] + ".out"
        with open(os.path.join(out_dir, out_name), "w") as fh:
            fh.write(solve(data))
    else:
        sys.stdout.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
