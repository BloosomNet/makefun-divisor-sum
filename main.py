import os
import sys
from math import gcd, isqrt

# Small primes for cheap trial division.
def _primes(limit=1000):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i*i::i] = b"\x00" * len(sieve[i*i::i])
    return [i for i in range(limit + 1) if sieve[i]]

PRIMES = _primes()

# Deterministic Miller-Rabin bases for n < 3.3e24 (covers < 2^62).
BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)

def is_prime(n):
    if n < 2:
        return False
    for p in BASES:
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in BASES:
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

def pollard(n):
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    # Brent's variant with batched gcd; deterministic polynomial seeds.
    for c in range(1, 100):
        y, r, q, g = 2, 1, 1, 1
        m = 128
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(m, r - k)):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
            if g == n:
                continue
        return g
    return n

def factor(n, out):
    if n == 1:
        return
    if is_prime(n):
        out[n] = out.get(n, 0) + 1
        return
    # Perfect square shortcut helps prime powers.
    r = isqrt(n)
    if r * r == n:
        sub = {}
        factor(r, sub)
        for p, e in sub.items():
            out[p] = out.get(p, 0) + 2 * e
        return
    d = pollard(n)
    factor(d, out)
    factor(n // d, out)

def sigma(x):
    if x == 1:
        return 1
    fac = {}
    n = x
    for p in PRIMES:
        if p * p > n:
            break
        if n % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            fac[p] = e
        if n == 1:
            break
    if n > 1:
        factor(n, fac)
    total = 1
    for p, e in fac.items():
        total *= (pow(p, e + 1) - 1) // (p - 1)
    return total

def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_path = None
    try:
        names = [f for f in os.listdir(in_dir) if f.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = names[0]
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read().split()
        out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
        out_path = os.path.join(out_dir, name[:-3] + ".out")
    else:
        data = sys.stdin.buffer.read().split()
    if not data:
        return
    nums = [int(t) for t in data]
    n = nums[0]
    vals = nums[1:1 + n]
    cache = {}
    out = []
    for v in vals:
        r = cache.get(v)
        if r is None:
            r = sigma(v)
            cache[v] = r
        out.append(str(r))
    text = "\n".join(out) + "\n"
    if out_path:
        with open(out_path, "w") as fh:
            fh.write(text)
    else:
        sys.stdout.write(text)

if __name__ == "__main__":
    main()
