# Patience helps, because prime factors rarely arrive in a hurry.
"""Exact divisor sums sigma(X) for X up to 2^62 - 1.

Reads the single file in /input (<id>.in: N, then N integers) and writes
one sigma value per line to /output/<id>.out.

Method: strip small prime factors with batched gcds against primorial
chunks, test the remainder with a deterministic Miller-Rabin set that is
valid below 2^64, peel perfect squares and cubes directly, and split any
remaining composite with Brent's variant of Pollard's rho using a fixed
sequence of polynomials (retrying with the next constant whenever a cycle
closes without exposing a factor). Everything is deterministic.
"""

import os
from math import gcd, isqrt


def _small_prime_chunks():
    """Primes up to 1000, grouped so each group's product stays below 2^62.

    One gcd against a group product then screens every prime in the group
    at C speed; only groups that hit need per-prime extraction.
    """
    limit = 1000
    flags = bytearray(b"\x01") * (limit + 1)
    flags[0:2] = b"\x00\x00"
    for i in range(2, 32):
        if flags[i]:
            start = i * i
            flags[start:limit + 1:i] = b"\x00" * ((limit - start) // i + 1)
    chunks = []
    group = []
    product = 1
    for p in range(2, limit + 1):
        if flags[p]:
            if product > (1 << 62) // p:
                chunks.append((product, group))
                group = []
                product = 1
            product *= p
            group.append(p)
    chunks.append((product, group))
    return chunks


_CHUNKS = _small_prime_chunks()

# Deterministic for every n < 2^64 (Sorenson-Webster / known 7-base set).
_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _is_prime(n):
    """Deterministic Miller-Rabin for odd n > 1 with no small factors."""
    d = n - 1
    s = ((d & -d).bit_length()) - 1
    d >>= s
    nm1 = n - 1
    for a in _BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == nm1:
                break
        else:
            return False
    return True


def _rho(n):
    """A proper divisor of composite odd n, via Brent's Pollard rho.

    Polynomials x^2 + c for c = 1, 2, 3, ... from the fixed start 2, with
    gcds batched over blocks of 256 steps and the difference product
    reduced mod n only once every four steps. If a cycle closes mod n
    without
    revealing a factor (batched gcd comes back as n and the step-by-step
    backtrack also reaches n), the next constant is tried, so inputs that
    defeat x^2 + 1 from 2 are still split.
    """
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        ys = y
        x = y
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r:
                ys = y
                step = r - k
                if step > 256:
                    step = 256
                for _ in range(step >> 2):
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                for _ in range(step & 3):
                    y = (y * y + c) % n
                    q *= x - y
                g = gcd(q % n, n)
                if g != 1:
                    break
                k += step
            r <<= 1
        if g == n:
            # Replay the last block one step at a time to isolate the hit.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
            if g == n:
                c += 1
                continue
        return g


def _sigma(x):
    factors = {}
    n = x
    for product, group in _CHUNKS:
        if n == 1:
            break
        if gcd(n, product) != 1:
            for p in group:
                if n % p == 0:
                    e = 0
                    while n % p == 0:
                        n //= p
                        e += 1
                    factors[p] = e
                    if n == 1:
                        break
    # Stack of (value, exponent multiplier); multipliers grow when a
    # perfect power is peeled so its root is factored only once.
    stack = [(n, 1)] if n > 1 else []
    while stack:
        m, mult = stack.pop()
        if m == 1:
            continue
        root = isqrt(m)
        if root * root == m:
            stack.append((root, mult * 2))
            continue
        cube = round(m ** (1.0 / 3.0))
        while (cube + 1) ** 3 <= m:
            cube += 1
        while cube ** 3 > m:
            cube -= 1
        if cube ** 3 == m:
            stack.append((cube, mult * 3))
            continue
        if _is_prime(m):
            factors[m] = factors.get(m, 0) + mult
            continue
        d = _rho(m)
        stack.append((d, mult))
        stack.append((m // d, mult))
    result = 1
    for p, e in factors.items():
        result *= (p ** (e + 1) - 1) // (p - 1)
    return result


def main():
    in_dir = os.environ.get("SIGMA_INPUT_DIR", "/input")
    out_dir = os.environ.get("SIGMA_OUTPUT_DIR", "/output")
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as handle:
        numbers = list(map(int, handle.read().split()))
    cache = {}
    lines = []
    for x in numbers[1:1 + numbers[0]]:
        value = cache.get(x)
        if value is None:
            value = _sigma(x)
            cache[x] = value
        lines.append(str(value))
    stem = name[:-3] if name.endswith(".in") else name.rsplit(".", 1)[0]
    with open(os.path.join(out_dir, stem + ".out"), "w") as handle:
        handle.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
