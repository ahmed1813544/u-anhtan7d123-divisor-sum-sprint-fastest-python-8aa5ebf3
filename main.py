"""Sum of divisors (sigma) for up to 128 integers below 2**62.

Design: trial division by small primes, a deterministic Miller-Rabin
test (bases valid for every n < 2**64), an exact integer square shortcut,
and Pollard's rho in Brent's batched form with fresh parameters on
retries. All arithmetic is exact Python integers; nothing is random
across runs (retry parameters are fixed functions of the input).
"""

import os
from math import gcd, isqrt

# ---------------------------------------------------------------- primes

def _sieve(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            step = i
            start = i * i
            sieve[start:limit + 1:step] = b"\x00" * ((limit - start) // step + 1)
    return [i for i in range(2, limit + 1) if sieve[i]]


SMALL_PRIMES = _sieve(1000)

# Bases that decide primality for every n < 2**64.
_MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    """Deterministic Miller-Rabin for n < 2**64 (n coprime to small primes)."""
    if n < 2:
        return False
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in _MR_BASES:
        a %= n
        if a == 0:
            return False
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


# ------------------------------------------------------------ Pollard rho

def _rho_brent(n, c, y):
    """One Brent run of Pollard's rho on composite n; factor or None."""
    r = 1
    q = 1
    g = 1
    while g == 1:
        x = y
        for _ in range(r):
            y = (y * y + c) % n
        k = 0
        while k < r and g == 1:
            ys = y
            lim = r - k
            if lim > 128:
                lim = 128
            for _ in range(lim):
                y = (y * y + c) % n
                q = (q * (x - y)) % n
            g = gcd(q, n)
            k += lim
        r <<= 1
        if r > (1 << 22):
            return None
    if g == n:
        g = 1
        steps = 0
        while g == 1 and steps < (1 << 20):
            ys = (ys * ys + c) % n
            g = gcd(ys - x, n)
            steps += 1
        if g == n or g == 1:
            return None
    return g


def _rho_factor(n):
    """Find a non-trivial factor of composite n, retrying parameters."""
    for attempt in range(16):
        c = 1 + attempt
        y = 2 + attempt * 3
        d = _rho_brent(n, c, y)
        if d is not None and 1 < d < n:
            return d
    # Last resort: plain Floyd rho with different polynomial constants,
    # gcds batched over 128 steps.
    for c in (7, 11, 13, 17, 19, 23):
        x = y = 2
        for _ in range(1 << 16):
            q = 1
            for _ in range(128):
                x = (x * x + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                q = (q * (x - y)) % n
            g = gcd(q, n)
            if g > 1:
                if g < n:
                    return g
                break
    return None


# ------------------------------------------------------------- factorise

def _factor_into(n, counts):
    """Append prime factors of n into dict counts (prime -> exponent)."""
    # Strip small factors once up front (cheap, kills smooth numbers);
    # every remainder pushed on the stack is already coprime to them.
    for p in SMALL_PRIMES:
        if n % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            counts[p] = counts.get(p, 0) + e
            if n == 1:
                return
    stack = [n]
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if is_prime(m):
            counts[m] = counts.get(m, 0) + 1
            continue
        r = isqrt(m)
        if r * r == m:
            stack.append(r)
            stack.append(r)
            continue
        d = _rho_factor(m)
        if d is None:
            # Should not happen; fall back to treating m as prime so we
            # still emit an answer rather than crashing.
            counts[m] = counts.get(m, 0) + 1
            continue
        stack.append(d)
        stack.append(m // d)


_CACHE = {}


def sigma(n):
    """Sum of all positive divisors of n."""
    got = _CACHE.get(n)
    if got is not None:
        return got
    counts = {}
    _factor_into(n, counts)
    total = 1
    for p, e in counts.items():
        total *= (pow(p, e + 1) - 1) // (p - 1)
    _CACHE[n] = total
    return total


# ------------------------------------------------------------------ main

def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    names = os.listdir(in_dir)
    name = names[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        tokens = fh.read().split()
    nums = [int(t) for t in tokens[1:]]
    stem = os.path.splitext(name)[0]
    out = "\n".join(str(sigma(x)) for x in nums) + "\n"
    with open(os.path.join(out_dir, stem + ".out"), "w") as fh:
        fh.write(out)


if __name__ == "__main__":
    main()
