import os
from math import gcd, isqrt

# Factor up to 128 integers below 2**62, fastest first.
# Small factors come out through one gcd against the primorial of the
# primes to 2000. Primality is tiered Miller-Rabin below 3.47e12 and
# Baillie-PSW above it. Hard remainders run Pollard-Brent five lanes at
# a time, packed into a single CRT integer so one squaring in C moves
# every lane; a lane that splits leaves the pack at the next gcd batch
# and the survivors repack into the smaller modulus.

def _primes_to(limit):
    flags = bytearray(b"\x01") * (limit + 1)
    flags[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if flags[i]:
            flags[i * i::i] = b"\x00" * len(flags[i * i::i])
    return [i for i in range(limit + 1) if flags[i]]

PRIMES = _primes_to(2000)
ODD_PRIMES = PRIMES[1:]
PRIMORIAL = 1
for _p in PRIMES:
    PRIMORIAL *= _p

# Pollard p-1 stage-one exponent, lcm(1..1000) by prime powers.
PM1_EXP = 1
for _p in _primes_to(1000):
    _q = _p
    while _q * _p <= 1000:
        _q *= _p
    PM1_EXP *= _q

def _jacobi(a, n):
    a %= n
    sign = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                sign = -sign
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            sign = -sign
        a %= n
    return sign if n == 1 else 0

def _lucas_pair(P, Q, D, k, n):
    """(U_k, V_k) of the Lucas sequence, by binary doubling."""
    U, V, Qk = 1, P % n, Q % n
    inv2 = (n + 1) // 2
    for bit in bin(k)[3:]:
        U = U * V % n
        V = (V * V - 2 * Qk) % n
        Qk = Qk * Qk % n
        if bit == "1":
            U, V = (P * U + V) * inv2 % n, (D * U + P * V) * inv2 % n
            Qk = Qk * Q % n
    return U, V

def _bpsw(n):
    """Baillie-PSW: strong Miller-Rabin base 2, then a strong Lucas
    test with Selfridge parameters. No counterexample exists below
    2**64, and every n here is below 2**62."""
    d = n - 1
    s = (d & -d).bit_length() - 1
    dd = d >> s
    x = pow(2, dd, n)
    if x != 1 and x != n - 1:
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    D = 5
    while True:
        j = _jacobi(D, n)
        if j == -1:
            break
        if j == 0:
            return abs(D) == n
        D = -(D + 2) if D > 0 else -(D - 2)
    Q = (1 - D) // 4
    dd = n + 1
    s = (dd & -dd).bit_length() - 1
    dd >>= s
    U, V = _lucas_pair(1, Q, D, dd, n)
    if U == 0 or V == 0:
        return True
    Qk = pow(Q, dd, n)
    for _ in range(s - 1):
        V = (V * V - 2 * Qk) % n
        Qk = Qk * Qk % n
        if V == 0:
            return True
    return False

def is_prime(n):
    # Callers only ask about n free of prime factors at or below 2000,
    # so anything under 2000**2 is settled without a test.
    if n < 4000000:
        return True
    if n >= 3474749660383:
        return _bpsw(n)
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
    else:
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

def strip_small(n, out):
    """Divide every prime factor <= 2000 out of n, appending each copy
    to out, and return what is left. The primorial gcd names the
    distinct small factors; the scan stops as soon as it is spent."""
    g = gcd(n, PRIMORIAL)
    if g == 1:
        return n
    for p in ODD_PRIMES:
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
    128 steps with the batch product reduced every four, polynomial
    constant walked up if a batch collides whole."""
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
                m = step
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

def _pack_pair(moduli, ys, xs):
    """Pack current and snapshot residues into two CRT integers that
    share each lane's cofactor weight."""
    total = 1
    for n in moduli:
        total *= n
    py = 0
    px = 0
    for n, yv, xv in zip(moduli, ys, xs):
        cofactor = total // n
        weight = cofactor * pow(cofactor, -1, n)
        py += yv * weight
        px += xv * weight
    return total, py % total, px % total

def _pm1_sweep(lanes, ys, xs, found):
    """One p-1 try on each lane still open at r=8192."""
    keep = []
    for i, n in enumerate(lanes):
        if n > (1 << 44):
            g = pm1_split(n)
            if g is not None:
                found[n] = g
                continue
        keep.append(i)
    return ([lanes[i] for i in keep], [ys[i] for i in keep],
            [xs[i] for i in keep])

def packed_brent(moduli):
    """Brent on up to five pairwise-coprime composites packed into one
    CRT integer. The phase state (advance or compare, steps left, r)
    survives a repack: when a lane splits at a gcd batch it drops out
    and the survivors continue in the smaller modulus from their own
    residues. Returns {n: proper factor}; absent lanes fall back to
    single brent."""
    lanes = list(moduli)
    ys = [2] * len(lanes)
    xs = [2] * len(lanes)
    found = {}
    r = 1
    comparing = False
    steps_left = r
    while lanes:
        total, y, x = _pack_pair(lanes, ys, xs)
        q = 1
        done = set()
        while True:
            while steps_left > 0:
                step = 128 if steps_left > 128 else steps_left
                batch_start = y
                if not comparing:
                    for _ in range(step):
                        y = (y * y + 1) % total
                else:
                    m = step
                    while m >= 2:
                        y = (y * y + 1) % total
                        q *= x - y
                        y = (y * y + 1) % total
                        q = q * (x - y) % total
                        m -= 2
                    if m:
                        y = (y * y + 1) % total
                        q = q * (x - y) % total
                    for i, n in enumerate(lanes):
                        g = gcd(q, n)
                        if g == 1:
                            continue
                        if g == n:
                            # Whole batch collided on this lane: replay
                            # it alone to isolate the factor.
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
                    q = 1
                steps_left -= step
                if done:
                    break
            if done:
                break
            if not comparing:
                comparing = True
                steps_left = r
            else:
                if r == 8192:
                    ys = [y % n for n in lanes]
                    xs = [x % n for n in lanes]
                    lanes, ys, xs = _pm1_sweep(lanes, ys, xs, found)
                    r <<= 1
                    comparing = False
                    steps_left = r
                    xs = list(ys)
                    done = {-1}
                    break
                r <<= 1
                comparing = False
                steps_left = r
                x = y
            if r > (1 << 22):
                return found
        if done == {-1}:
            if not lanes:
                break
            continue
        next_lanes = []
        next_ys = []
        next_xs = []
        for i, n in enumerate(lanes):
            if i in done:
                continue
            next_lanes.append(n)
            next_ys.append(y % n)
            next_xs.append(x % n)
        lanes, ys, xs = next_lanes, next_ys, next_xs
        if steps_left == 0:
            if not comparing:
                comparing = True
                steps_left = r
            else:
                if r == 8192:
                    lanes, ys, xs = _pm1_sweep(lanes, ys, xs, found)
                r <<= 1
                comparing = False
                steps_left = r
                xs = list(ys)
        if r > (1 << 22):
            break
    return found

def factor_all(nums):
    """Map each distinct input to its sorted prime factors."""
    answers = {}
    pending = []

    def classify(m, out):
        # m is odd, above 1, and free of prime factors <= 2000.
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

    # Largest first, sorted once, so packed groups hold similar sizes.
    pending.sort(key=lambda item: -item[0].bit_length())
    while pending:
        group, pending = pending[:5], pending[5:]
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
