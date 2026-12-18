# Divisor Sum Sprint: Fastest Python

`main.py` (Python 3.13, standard library only) reads N and then N
integers X (2 to 2^62-1) from the single file in `/input` and writes
sigma(X), the exact sum of all positive divisors of each X, one per
line, to the matching file in `/output`.

Method: trial division by small primes, a deterministic Miller-Rabin
test valid below 2^64, and Pollard-Brent factorisation with fallback
constants for the hard semiprime cases, then the multiplicative
divisor-sum formula over the prime factorisation. Exact integer
arithmetic throughout, so sums past 2^64 stay correct.
