import os
from math import gcd, isqrt

# Primes below 1000 and their product (primorial), for trial division.
_sieve = bytearray(b"\x01") * 1000
PRIMES = []
PRIMORIAL = 1
for _i in range(2, 1000):
    if _sieve[_i]:
        PRIMES.append(_i)
        PRIMORIAL *= _i
        _sieve[_i * _i :: _i] = b"\x00" * len(_sieve[_i * _i :: _i])


def is_prime(n):
    # Strong test to the first 12 prime bases: deterministic below 2^64.
    if n < 2:
        return False
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in PRIMES[:12]:
        if a % n == 0:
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


def rho(n):
    # Pollard-Brent, batched gcd; restart on the next constant if a
    # cycle closes without splitting n.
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
                for _ in range(min(128, r - k)):
                    y = (y * y + c) % n
                    q = q * (x - y) % n  # sign is irrelevant to the gcd
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:  # both factors landed in one batch: replay it slowly
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1


def factor(n, out):
    # Add n's prime factorization into out (prime -> exponent).
    if n == 1:
        return
    g = gcd(n, PRIMORIAL)
    if g > 1:
        for p in PRIMES:
            if g % p == 0:
                e = 0
                while n % p == 0:
                    n //= p
                    e += 1
                out[p] = out.get(p, 0) + e
                if n == 1:
                    return
    r = isqrt(n)
    if r * r == n:
        sub = {}
        factor(r, sub)
        for p, e in sub.items():
            out[p] = out.get(p, 0) + 2 * e
        return
    # Leftover is coprime to all primes below 1000, so below 1000^2
    # it must be prime.
    if n < 1000000 or is_prime(n):
        out[n] = out.get(n, 0) + 1
        return
    d = rho(n)
    factor(d, out)
    factor(n // d, out)


def sigma(x):
    fac = {}
    factor(x, fac)
    total = 1
    for p, e in fac.items():
        total *= (p ** (e + 1) - 1) // (p - 1)
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = next(f for f in os.listdir(in_dir) if f.endswith(".in"))
    with open(os.path.join(in_dir, name), "rb") as fh:
        nums = list(map(int, fh.read().split()))
    cache = {}
    lines = []
    for x in nums[1 : 1 + nums[0]]:
        if x not in cache:
            cache[x] = str(sigma(x))
        lines.append(cache[x])
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, name[:-3] + ".out")
    with open(out_path, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    os.chmod(out_path, 0o644)


if __name__ == "__main__":
    main()
