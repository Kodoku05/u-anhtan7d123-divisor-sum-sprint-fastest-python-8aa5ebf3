"""Divisor Sum Sprint: exact sigma(X) for X in [2, 2^62).

Reads N then N integers from the single file in /input and writes
sigma(X), the sum of all positive divisors, one per line to the
matching file in /output. Standard library only.

Method: sieve small primes for trial division, deterministic
Miller-Rabin for 64-bit integers, Pollard-Brent factorisation for
the hard composite remainder, then the multiplicative formula
sigma(p^a) = (p^(a+1) - 1) / (p - 1) over the factorisation.
"""
import os
import sys
from math import gcd, isqrt


def small_primes(limit=1000):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            step = i
            start = i * i
            sieve[start:limit + 1:step] = b"\x00" * ((limit - start) // step + 1)
    return [i for i, ok in enumerate(sieve) if ok]


SMALL = small_primes()
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    if n < 2:
        return False
    for p in SMALL:
        if n % p == 0:
            return n == p
        if p * p > n:
            return True
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in BASES:
        if a % n == 0:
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


def pollard_brent(n):
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    for seed in range(1, 64):
        y = seed + 1
        c = seed * 7 + 1
        m = 128
        g = r = q = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(m, r - k)):
                    y = (y * y + c) % n
                    q = q * abs(x - y) % n
                g = gcd(q, n)
                k += m
            r *= 2
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
        if g != n:
            return g
    return n


def factor(n, out):
    if n == 1:
        return
    if is_prime(n):
        out[n] = out.get(n, 0) + 1
        return
    root = isqrt(n)
    if root * root == n and is_prime(root):
        out[root] = out.get(root, 0) + 2
        return
    d = pollard_brent(n)
    factor(d, out)
    factor(n // d, out)


def sigma(x):
    if x == 1:
        return 1
    fac = {}
    n = x
    for p in SMALL:
        if p * p > n:
            break
        if n % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            fac[p] = e
    if n > 1:
        factor(n, fac)
    total = 1
    for p, e in fac.items():
        total *= (pow(p, e + 1) - 1) // (p - 1)
    return total


def main():
    names = sorted(os.listdir("/input"))
    if not names:
        return 1
    name = names[0]
    with open(os.path.join("/input", name), "rb") as fh:
        data = fh.read().split()
    if not data:
        return 1
    count = int(data[0])
    values = [int(tok) for tok in data[1:1 + count]]
    os.makedirs("/output", exist_ok=True)
    cache = {}
    lines = []
    for v in values:
        if v not in cache:
            cache[v] = sigma(v)
        lines.append(str(cache[v]))
    with open(os.path.join("/output", name), "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
