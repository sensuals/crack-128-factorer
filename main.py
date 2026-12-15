import os
from math import gcd, isqrt

# Odd primes below 1000, grouped into chunks whose product stays under
# 2**62 so one gcd per chunk tests the whole chunk at once.
def _chunks():
    sieve = bytearray(b"\x01") * 1000
    primes = []
    for i in range(3, 1000, 2):
        if sieve[i]:
            primes.append(i)
            step = i * 2
            start = i * i
            if start < 1000:
                sieve[start:1000:step] = b"\x00" * ((999 - start) // step + 1)
    chunks = []
    prod = 1
    group = []
    for p in primes:
        if prod > (1 << 62) // p:
            chunks.append((prod, group))
            prod = 1
            group = []
        prod *= p
        group.append(p)
    if group:
        chunks.append((prod, group))
    return chunks

CHUNKS = _chunks()
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)

def is_prime(n):
    # n has no prime factor below 1000, so below 1000**2 it is prime.
    if n < 1000000:
        return True
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    # Tiered deterministic base sets, each exact below its bound; the
    # seven-base set covers everything under 2**64.
    bases = BASES
    if n < 9080191:
        bases = (31, 73)
    elif n < 4759123141:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 3474749660383:
        bases = (2, 3, 5, 7, 11, 13)
    for a in bases:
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

def rho(n):
    # Pollard-Brent with batched gcd; deterministic seeds, c walks up on
    # the rare full collision.
    c = 1
    while True:
        y = 2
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
                m = r - k
                if m > 128:
                    m = 128
                batch = m
                # Four differences ride into q before the mod, so the
                # batch pays one reduction per four steps.
                while m >= 4:
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    m -= 4
                for _ in range(m):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += batch
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1

def factor(n, out):
    # n odd, no prime factor below 1000.
    if n == 1:
        return
    if is_prime(n):
        out.append(n)
        return
    r = isqrt(n)
    if r * r == n:
        factor(r, out)
        factor(r, out)
        return
    d = rho(n)
    factor(d, out)
    factor(n // d, out)

def solve_one(orig, cache):
    got = cache.get(orig)
    x = orig
    if got is not None:
        return got
    out = []
    twos = (x & -x).bit_length() - 1
    if twos:
        out.extend([2] * twos)
        x >>= twos
    if x > 1:
        for prod, group in CHUNKS:
            if x == 1:
                break
            if group[0] * group[0] > x:
                break
            if gcd(x, prod) > 1:
                for p in group:
                    if p * p > x:
                        break
                    while x % p == 0:
                        out.append(p)
                        x //= p
                    if x == 1:
                        break
        if x > 1:
            rest = []
            factor(x, rest)
            rest.sort()
            out.extend(rest)
    line = " ".join(map(str, out))
    cache[orig] = line
    return line

def main():
    indir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    outdir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = os.listdir(indir)[0]
    with open(os.path.join(indir, name), "rb") as f:
        data = f.read().split()
    nums = list(map(int, data[1:]))
    cache = {}
    lines = []
    for x in nums:
        lines.append(solve_one(x, cache))
    outname = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(outdir, outname), "w") as f:
        f.write("\n".join(lines))
        f.write("\n")

main()
