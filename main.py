import os
from math import gcd, isqrt

# Prime table to 1000 and its primorial. One gcd against the primorial
# tells whether a number carries any small prime factor at all, and the
# gcd itself is the product of the distinct ones it carries.
def _primes_to(limit):
    flags = bytearray(b"\x01") * (limit + 1)
    flags[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if flags[i]:
            flags[i * i::i] = b"\x00" * len(flags[i * i::i])
    return [i for i in range(limit + 1) if flags[i]]

PRIMES = _primes_to(1000)
PRIMORIAL = 1
for _p in PRIMES:
    PRIMORIAL *= _p

# Pollard p-1 stage-one exponent: lcm(1..1000), built prime power by
# prime power.
PM1_EXP = 1
for _p in PRIMES:
    _q = _p
    while _q * _p <= 1000:
        _q *= _p
    PM1_EXP *= _q

SINCLAIR = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)

def is_prime(n):
    # Callers only ask about n with no prime factor at or below 1000,
    # so anything under 1000**2 is settled without a test.
    if n < 1000000:
        return True
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    # Deterministic Miller-Rabin tiers, each exact below its bound.
    if n < 9080191:
        bases = (31, 73)
    elif n < 4759123141:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 3474749660383:
        bases = (2, 3, 5, 7, 11, 13)
    else:
        bases = SINCLAIR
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

def strip_small(n, out):
    """Divide every prime factor <= 1000 out of n, appending each copy
    to out, and return what is left."""
    g = gcd(n, PRIMORIAL)
    if g == 1:
        return n
    for p in PRIMES:
        if p * p > g:
            # What remains of g is prime: smaller factors are gone.
            while n % g == 0:
                out.append(g)
                n //= g
            return n
        if g % p == 0:
            while n % p == 0:
                out.append(p)
                n //= p
            g //= p
            if g == 1:
                return n
    return n

def pm1_split(n):
    """One Pollard p-1 stage-one try; a proper factor or None."""
    g = gcd(pow(2, PM1_EXP, n) - 1, n)
    if g == n:
        g = gcd(pow(3, PM1_EXP, n) - 1, n)
    if 1 < g < n:
        return g
    return None

def brent(n):
    """A proper factor of composite n: Pollard-Brent, gcd batched over
    128 steps, polynomial constant walked up if a batch collides whole."""
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        while g == 1 and r <= (1 << 21):
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                step = 128 if r - k > 128 else r - k
                for _ in range(step):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if 1 < g < n:
            return g
        c += 1

def _crt_pack(moduli, residues):
    """Pack residues into one integer modulo the product, so a single
    squaring advances every lane at once in C big-int arithmetic."""
    total = 1
    for n in moduli:
        total *= n
    packed = 0
    for n, y in zip(moduli, residues):
        cofactor = total // n
        packed += y * cofactor * pow(cofactor, -1, n)
    return total, packed % total

def packed_brent(moduli):
    """Run Brent on up to four pairwise-coprime composites packed into
    one CRT integer. Lanes that split drop out and the rest repack at
    each doubling boundary; a lane still open at r=8192 gets one p-1
    try. Returns {n: proper factor}; absent lanes fall back to brent."""
    lanes = list(moduli)
    starts = [2] * len(lanes)
    found = {}
    r = 1
    while lanes:
        total, y = _crt_pack(lanes, starts)
        x = y
        for _ in range(r):
            y = (y * y + 1) % total
        q = 1
        done = set()
        k = 0
        while k < r:
            batch_start = y
            step = 128 if r - k > 128 else r - k
            for _ in range(step):
                y = (y * y + 1) % total
                q = q * (x - y) % total
            for i, n in enumerate(lanes):
                if i in done:
                    continue
                g = gcd(q, n)
                if g == 1:
                    continue
                if g == n:
                    # Whole batch collided on this lane: replay it step
                    # by step to isolate the factor.
                    xv = x % n
                    yv = batch_start % n
                    gg = 1
                    for _ in range(step + 2):
                        yv = (yv * yv + 1) % n
                        gg = gcd(xv - yv, n)
                        if gg != 1:
                            break
                    if 1 < gg < n:
                        found[n] = gg
                else:
                    found[n] = g
                done.add(i)
            k += 128
            if len(done) == len(lanes):
                break
        if len(done) == len(lanes):
            break
        next_lanes = []
        next_starts = []
        for i, n in enumerate(lanes):
            if i in done:
                continue
            if r == 8192 and n > (1 << 44):
                g = pm1_split(n)
                if g is not None:
                    found[n] = g
                    continue
            next_lanes.append(n)
            next_starts.append(y % n)
        lanes, starts = next_lanes, next_starts
        r <<= 1
        if r > (1 << 22):
            break
    return found

def factor_all(nums):
    """Map each distinct input to its sorted prime factors."""
    answers = {}
    pending = []  # (composite remainder, factor list it belongs to)

    def classify(m, out):
        # m is odd, above 1, and free of prime factors <= 1000.
        if is_prime(m):
            out.append(m)
            return
        root = isqrt(m)
        if root * root == m:
            classify(root, out)
            classify(root, out)
            return
        if m > (1 << 56):
            # Brent is dear at this size; a p-1 stage often is not.
            g = pm1_split(m)
            if g is not None:
                classify(g, out)
                classify(m // g, out)
                return
        pending.append((m, out))

    for value in nums:
        if value in answers:
            continue
        out = []
        m = value
        twos = (m & -m).bit_length() - 1
        if twos:
            out.extend([2] * twos)
            m >>= twos
        if m > 1:
            m = strip_small(m, out)
            if m > 1:
                classify(m, out)
        answers[value] = out

    while pending:
        # Largest first, so each packed group holds similar sizes and
        # its lanes finish together.
        pending.sort(key=lambda item: -item[0].bit_length())
        group, pending = pending[:4], pending[4:]
        moduli = [m for m, _ in group]
        splits = {}
        if len(moduli) > 1 and len(set(moduli)) == len(moduli):
            coprime = True
            for i in range(len(moduli)):
                for j in range(i + 1, len(moduli)):
                    if gcd(moduli[i], moduli[j]) > 1:
                        coprime = False
            if coprime:
                splits = packed_brent(moduli)
        for m, out in group:
            d = splits.get(m)
            if d is None:
                d = brent(m)
            classify(d, out)
            classify(m // d, out)

    return {value: sorted(out) for value, out in answers.items()}

def main():
    indir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    outdir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = os.listdir(indir)[0]
    with open(os.path.join(indir, name), "rb") as f:
        data = list(map(int, f.read().split()))
    nums = data[1:1 + data[0]]
    answers = factor_all(nums)
    lines = [" ".join(map(str, answers[x])) for x in nums]
    outname = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(outdir, outname), "w") as f:
        f.write("\n".join(lines))
        f.write("\n")

main()
