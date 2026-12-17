#!/usr/bin/env python3
"""sigma(X) for up to 128 integers X <= 2^62 - 1.

Reads /input, writes /output.  Input format: first integer N followed by
N integers (a bare list of integers without the count is also accepted).
Output: one sigma value per line.

Method: trial division by small primes, deterministic Miller-Rabin for
< 2^64 (7 known bases), perfect-square shortcut via isqrt, and
Pollard-Brent rho with batched gcd for the remaining composites.
Standard library only.
"""
import sys
from math import gcd, isqrt
from random import Random

# Deterministic Miller-Rabin bases for n < 2^64.
_MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _small_primes(limit=1000):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * ((limit - i * i) // i + 1)
    return [i for i in range(limit + 1) if sieve[i]]


_SMALL_PRIMES = _small_primes()


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in _MR_BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _pollard_brent(n, rng):
    """Return a nontrivial factor of composite n."""
    if n % 2 == 0:
        return 2
    while True:
        y = rng.randrange(1, n)
        c = rng.randrange(1, n)
        m = 128
        g = 1
        r = 1
        q = 1
        x = ys = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = m if m < r - k else r - k
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = (q * (x - y)) % n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            # Backtrack one step at a time inside the last batch.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
            if g == n:
                continue  # unlucky polynomial; retry with fresh parameters
        return g


def _factor_into(n, rng, out):
    """Append prime factors of n (with multiplicity) to out."""
    if n == 1:
        return
    if is_prime(n):
        out.append(n)
        return
    root = isqrt(n)
    if root * root == n:
        _factor_into(root, rng, out)
        _factor_into(root, rng, out)
        return
    d = _pollard_brent(n, rng)
    _factor_into(d, rng, out)
    _factor_into(n // d, rng, out)


_sigma_cache = {}


def sigma(n):
    if n <= 1:
        return n  # sigma(0) taken as 0, sigma(1) = 1
    cached = _sigma_cache.get(n)
    if cached is not None:
        return cached
    m = n
    result = 1
    for p in _SMALL_PRIMES:
        if p * p > m:
            break
        if m % p == 0:
            term = 1
            power = 1
            while m % p == 0:
                m //= p
                power *= p
                term += power
            result *= term
            if m == 1:
                break
    if m > 1:
        if is_prime(m):
            result *= m + 1
        else:
            factors = []
            _factor_into(m, Random(m ^ 0x9E3779B97F4A7C15), factors)
            factors.sort()
            i = 0
            while i < len(factors):
                p = factors[i]
                term = 1
                power = 1
                while i < len(factors) and factors[i] == p:
                    i += 1
                    power *= p
                    term += power
                result *= term
    _sigma_cache[n] = result
    return result


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    if len(nums) >= 2 and 1 <= nums[0] <= 128 and len(nums) - 1 >= nums[0]:
        values = nums[1 : 1 + nums[0]]
    else:
        values = nums
    return "\n".join(str(sigma(v)) for v in values) + "\n"


def main():
    try:
        with open("/input", "rb") as fh:
            data = fh.read()
    except OSError:
        data = sys.stdin.buffer.read()
    out = solve(data)
    try:
        with open("/output", "w") as fh:
            fh.write(out)
    except OSError:
        sys.stdout.write(out)


if __name__ == "__main__":
    main()
