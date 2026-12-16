# SPDX-License-Identifier: 0BSD
"""Exact divisor sums sigma(X) for X < 2**62, built for CPU time.

Pipeline per number: strip prime factors up to 1000 with chunked
primorial gcds (C-level), prove primality with the deterministic
seven-base Miller-Rabin set that is exact below 2**64, and split
remaining composites with Brent's variant of Pollard rho using a
fixed polynomial sequence, so every run is byte-identical.
"""
from math import gcd, isqrt
from os import environ, listdir, _exit
from os.path import join


def _small_prime_chunks(limit=1000):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            step = i
            start = i * i
            sieve[start:limit + 1:step] = b"\x00" * ((limit - start) // step + 1)
    chunks = []
    product = 1
    members = []
    for p in range(2, limit + 1):
        if not sieve[p]:
            continue
        if product > (1 << 62) // p:
            chunks.append((product, members))
            product = 1
            members = []
        product *= p
        members.append(p)
    if members:
        chunks.append((product, members))
    return chunks


_CHUNKS = _small_prime_chunks()
_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in _BASES:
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


def _rho(n):
    """One nontrivial factor of composite n, Brent cycle search.

    Batch 128 with the accumulator reduced mod n every step measured
    fastest locally (256/64 and unreduced accumulation were slower);
    the polynomial sequence is fixed so runs stay deterministic.
    """
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    _gcd = gcd
    c = 1
    while True:
        y = 2 + c
        r = 1
        q = 1
        g = 1
        x = y
        ys = y
        while g == 1 and r <= (1 << 21):
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                take = r - k
                if take > 128:
                    take = 128
                for _ in range(take):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = _gcd(q, n)
                k += take
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = _gcd(x - ys, n)
        if 1 < g < n:
            return g
        c += 2


def _collect(m, factors):
    stack = [m]
    while stack:
        v = stack.pop()
        if v == 1:
            continue
        if _is_prime(v):
            factors[v] = factors.get(v, 0) + 1
            continue
        root = isqrt(v)
        if root * root == v:
            stack.append(root)
            stack.append(root)
            continue
        d = _rho(v)
        stack.append(d)
        stack.append(v // d)


def sigma(x):
    factors = {}
    m = x
    for product, members in _CHUNKS:
        if m == 1:
            break
        if gcd(m, product) == 1:
            continue
        for p in members:
            if m % p == 0:
                e = 0
                while m % p == 0:
                    m //= p
                    e += 1
                factors[p] = e
                if m == 1:
                    break
    if m > 1:
        _collect(m, factors)
    total = 1
    for p, e in factors.items():
        # (p**(e+1) - 1) // (p - 1), accumulated to stay exact.
        term = 1
        power = 1
        for _ in range(e):
            power *= p
            term += power
        total *= term
    return total


def main():
    in_dir = environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    for entry in listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    with open(join(in_dir, name), "rb") as fh:
        data = fh.read()
    numbers = list(map(int, data.split()))
    count = numbers[0] if numbers else 0
    cache = {}
    lines = []
    for x in numbers[1:1 + count]:
        hit = cache.get(x)
        if hit is None:
            hit = str(sigma(x))
            cache[x] = hit
        lines.append(hit)
    with open(join(out_dir, name[:-3] + ".out"), "wb") as fh:
        fh.write(("\n".join(lines) + "\n").encode())


if __name__ == "__main__":
    main()
    _exit(0)
