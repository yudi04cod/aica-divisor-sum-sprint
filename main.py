"""Exact sigma(X) for X < 2^62.

Pipeline per distinct X: one gcd against the primorial of the primes
below 1000 strips all small factors (far cheaper than trial division);
a perfect-square check handles prime squares; deterministic
Miller-Rabin (the 7-base set valid below 2^64) settles primes; the
remaining hard composites are factored together by Pollard-Brent run
modulo the product of a group of them, so one big-int iteration
advances every member of the group at once (CRT projection).  Any
member the batch run cannot split falls back to individual
Pollard-Brent with fresh polynomial constants/starts.
"""

from math import gcd, isqrt
from os import listdir
import sys

# Primes below 1000 and their product.
_SMALL = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61,
    67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137,
    139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199,
    211, 223, 227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277,
    281, 283, 293, 307, 311, 313, 317, 331, 337, 347, 349, 353, 359,
    367, 373, 379, 383, 389, 397, 401, 409, 419, 421, 431, 433, 439,
    443, 449, 457, 461, 463, 467, 479, 487, 491, 499, 503, 509, 521,
    523, 541, 547, 557, 563, 569, 571, 577, 587, 593, 599, 601, 607,
    613, 617, 619, 631, 641, 643, 647, 653, 659, 661, 673, 677, 683,
    691, 701, 709, 719, 727, 733, 739, 743, 751, 757, 761, 769, 773,
    787, 797, 809, 811, 821, 823, 827, 829, 839, 853, 857, 859, 863,
    877, 881, 883, 887, 907, 911, 919, 929, 937, 941, 947, 953, 967,
    971, 977, 983, 991, 997,
)
_PRIMORIAL = 19590340644999083431262508198206381046123972390589368223882605328968666316379870661851951648789482321596229559115436019149189529725215266728292282990852649023362731392404017939142010958261393634959471483757196721672243410067118516227661133135192488848989914892157188308679896875137439519338903968094905549750386407106033836586660683539201011635917900039904495065203299749542985993134669814805318474080581207891125910

# Deterministic for n < 2^64; (2, 7, 61) alone is exact below 2^32.
_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
_BASES_SMALL = (2, 7, 61)


def _is_prime(n):
    """Deterministic Miller-Rabin; n odd, no factor below 1000, n >= 10^6."""
    d = n - 1
    s = (d & -d).bit_length() - 1  # exponent of 2 in n-1
    d >>= s
    nm1 = n - 1
    # Every base is already below n (small bases <= 61 < 10^6 <= n;
    # the 7-base set is used only for n >= 2^32, above its largest
    # base), so no a %= n reduction or a == 0 guard is needed.
    for a in _BASES_SMALL if n < 4294967296 else _BASES:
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


def _pollard_one(n):
    """A nontrivial factor of composite n; retries fresh constants/starts."""
    c = 1
    while True:
        c += 1
        y = 2 if c & 1 else 3
        r = 1
        q = 1
        g = 1
        x = ys = 0
        while g == 1 and r <= 1 << 21:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                m = 128 if r - k > 128 else r - k
                for _ in range(m >> 3):
                    y = (y * y + c) % n
                    d = x - y
                    y = (y * y + c) % n
                    d *= x - y
                    y = (y * y + c) % n
                    d *= x - y
                    y = (y * y + c) % n
                    d *= x - y
                    y = (y * y + c) % n
                    d *= x - y
                    y = (y * y + c) % n
                    d *= x - y
                    y = (y * y + c) % n
                    d *= x - y
                    y = (y * y + c) % n
                    d *= x - y
                    q = q * d % n
                for _ in range(m & 7):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            # Backtrack one step at a time to isolate a single factor.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if 1 < g < n:
            return g
        # g == n (both factors collided together) or the step cap was
        # hit: loop with the next polynomial constant and start.


def _pollard_batch(ns):
    """Split hard composites together, Pollard-Brent modulo group products.

    Returns {n: factor or None}; None means use _pollard_one instead.
    Groups of four (largest spread round-robin) measured fastest: one
    ~250-bit iteration replaces four 62-bit ones.  Members drop out of
    their group as soon as a factor shows, shrinking the modulus.
    """
    out = {}
    ordered = sorted(ns, reverse=True)
    ngroups = (len(ordered) + 3) // 4
    groups = [ordered[i::ngroups] for i in range(ngroups)]
    for group in groups:
        rem = group
        mod = 1
        for n in rem:
            mod *= n
        y = 2
        r = 1
        q = 1
        while rem:
            x = y
            for _ in range(r):
                y = (y * y + 1) % mod
            k = 0
            while k < r and rem:
                m = 128 if r - k > 128 else r - k
                for _ in range(m >> 1):
                    y = (y * y + 1) % mod
                    d = x - y
                    y = (y * y + 1) % mod
                    d *= x - y
                    q = q * d % mod
                if m & 1:
                    y = (y * y + 1) % mod
                    q = q * (x - y) % mod
                k += m
                g = gcd(q, mod)
                if g > 1:
                    still = []
                    for n in rem:
                        gn = gcd(g, n)
                        if gn == 1:
                            still.append(n)
                        elif gn == n:
                            out[n] = None
                        else:
                            out[n] = gn
                    rem = still
                    if not rem:
                        break
                    mod = 1
                    for n in rem:
                        mod *= n
                    y %= mod
                    x %= mod
                    q %= mod
                    if q == 0:
                        q = 1
            r <<= 1
            if r > 1 << 21:
                for n in rem:
                    out[n] = None
                break
    return out


def _sigmas(xs):
    """sigma(x) for each x in xs (distinct values)."""
    facs = [dict() for _ in xs]
    # Work stack of (index, value, exponent multiplier).
    stack = [(i, x, 1) for i, x in enumerate(xs) if x > 1]
    while stack:
        hard = {}  # value -> [(index, multiplier), ...]
        while stack:
            i, m, mult = stack.pop()
            fac = facs[i]
            g = gcd(m, _PRIMORIAL)
            # g is squarefree (it divides the primorial), so its prime
            # factors come out in increasing order: resume each scan
            # past the previous factor instead of retesting every
            # smaller prime against the shrinking g.  Smooth inputs
            # with many distinct small factors drop from quadratic to
            # linear in their factor count.
            si = 0
            while g > 1:
                while True:
                    p = _SMALL[si]
                    si += 1
                    if p * p > g:
                        p = g
                        break
                    if g % p == 0:
                        break
                e = 0
                while m % p == 0:
                    m //= p
                    e += 1
                fac[p] = fac.get(p, 0) + mult * e
                while g % p == 0:
                    g //= p
            if m == 1:
                continue
            root = isqrt(m)
            if root * root == m:
                stack.append((i, root, mult * 2))
            elif m < 1000000 or _is_prime(m):
                # No factor below 1000 and m < 1000^2 implies prime.
                fac[m] = fac.get(m, 0) + mult
            else:
                hard.setdefault(m, []).append((i, mult))
        if not hard:
            break
        split = _pollard_batch(list(hard))
        for m, jobs in hard.items():
            d = split[m]
            if d is None:
                d = _pollard_one(m)
            other = m // d
            for i, mult in jobs:
                stack.append((i, d, mult))
                stack.append((i, other, mult))
    result = []
    for fac in facs:
        sigma = 1
        for p, e in fac.items():
            # Exponent 1 is the common case (every distinct large
            # prime factor): p + 1 needs no pow or division.
            sigma *= p + 1 if e == 1 else (pow(p, e + 1) - 1) // (p - 1)
        result.append(sigma)
    return result


def main():
    try:
        names = [name for name in listdir("/input") if name.endswith(".in")]
    except OSError:
        names = []
    if names:
        stem = names[0][:-3]
        with open("/input/" + names[0], "rb") as fh:
            data = fh.read()
    else:
        stem = None
        data = sys.stdin.buffer.read()
    nums = list(map(int, data.split()))
    xs = nums[1:1 + nums[0]] if nums else []
    distinct = list(dict.fromkeys(xs))
    sigma_of = dict(zip(distinct, _sigmas(distinct)))
    out = "\n".join(str(sigma_of[x]) for x in xs)
    if xs:
        out += "\n"
    if stem is None:
        sys.stdout.write(out)
    else:
        with open("/output/" + stem + ".out", "w") as fh:
            fh.write(out)


if __name__ == "__main__":
    main()
