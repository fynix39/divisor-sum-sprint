"""Divisor Sum Sprint: sigma(X) for up to 128 integers below 2^62.

Strategy, fastest first:
  1. Strip every prime factor <= 1000 with a single gcd against their
     primorial (one C call instead of 168 trial divisions); only when the
     gcd hits do we walk the small-prime table to read off exponents.
  2. Perfect-square and perfect-cube shortcuts via isqrt/cbrt, so prime
     powers never reach Pollard rho; a remainder below 1009^2 with no
     factor <= 1000 is prime outright.
  3. Deterministic Miller-Rabin with the built-in three-argument pow:
     Sinclair's seven bases for large n (< 2^64), fewer prime bases for
     smaller n where the known pseudoprime bounds allow it.
  4. Pollard-Brent rho with batch gcd (128 steps per gcd), an unrolled
     inner loop, no abs() in the product accumulation, and a deterministic
     restart sequence (c = 1, 2, 3, ...) for the inputs on which one
     polynomial cycles without splitting.
Duplicate inputs are answered from a cache.  Input comes from the single
file in MAKEFUN_INPUT_DIR (default /input), answers go to the matching
file in MAKEFUN_OUTPUT_DIR (default /output); stdin/stdout are the
fallback when no input directory exists.
"""

import os
from math import cbrt, gcd, isqrt

# Product of all primes <= 1000 (1380 bits).
PRIMORIAL = 0xbe0f0c31d0243c3e18b15e7eb8fd4a97f3ae4a5a61753efe596658ed204dbc89152cce4f6d45ff31e75e47af0d9ee0769cc2359ed51b3d07670fa3841bfb1ab25c81a32286bc76a00d1099cda6579441ac501c02fc26f0af5f8cc3be08a0bf94463ca1907448cce8674a9e295c0ae0e69e87c82733ac3152cbb92ef1bcbd031323b19855bf71377f659746fb77fab5061f6f26bf8cac3eb81bfac313af73f48414820594f2bbfa1772ed42696
SMALL_PRIMES = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61,
    67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137,
    139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211,
    223, 227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283,
    293, 307, 311, 313, 317, 331, 337, 347, 349, 353, 359, 367, 373, 379,
    383, 389, 397, 401, 409, 419, 421, 431, 433, 439, 443, 449, 457, 461,
    463, 467, 479, 487, 491, 499, 503, 509, 521, 523, 541, 547, 557, 563,
    569, 571, 577, 587, 593, 599, 601, 607, 613, 617, 619, 631, 641, 643,
    647, 653, 659, 661, 673, 677, 683, 691, 701, 709, 719, 727, 733, 739,
    743, 751, 757, 761, 769, 773, 787, 797, 809, 811, 821, 823, 827, 829,
    839, 853, 857, 859, 863, 877, 881, 883, 887, 907, 911, 919, 929, 937,
    941, 947, 953, 967, 971, 977, 983, 991, 997,
)
# Deterministic for every n < 2^64.
MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
# Smaller n need fewer bases: the first five prime bases decide every
# n < 2152302898747, the first six every n < 3474749660383.
MR_BASES_5 = (2, 3, 5, 7, 11)
MR_BASES_6 = (2, 3, 5, 7, 11, 13)


def is_prime(n):
    """Deterministic Miller-Rabin; caller guarantees n odd, n > 1000,
    and n coprime to every prime <= 1000."""
    if n < 2152302898747:
        bases = MR_BASES_5
    elif n < 3474749660383:
        bases = MR_BASES_6
    else:
        # n exceeds every Sinclair base here, so no base can vanish
        # mod n (a prime divisor of a base, e.g. 407521 | 9780504,
        # falls in the small-n tiers above instead).
        bases = MR_BASES
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in bases:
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


def pollard_brent(n):
    """Return a nontrivial factor of composite n (odd, no factor <= 1000)."""
    c = 1
    while True:
        y = 2
        r = 1
        g = 1
        ys = 2
        x = 2
        while g == 1 and r <= 1 << 22:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r:
                ys = y
                lim = 128 if r - k > 128 else r - k
                q = 1
                for _ in range(lim // 4):
                    # Defer q's reduction: three unreduced multiplies
                    # (q stays under ~250 bits) then one mod, instead
                    # of a mod per step.
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                for _ in range(lim & 3):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                if g != 1:
                    break
                k += 128
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if 1 < g < n:
            return g
        c += 1  # this polynomial cycled without splitting; try the next


def collect(n, mult, factors):
    """Add the prime factorization of n (exponents scaled by mult)."""
    g = gcd(n, PRIMORIAL)
    if g > 1:
        for p in SMALL_PRIMES:
            if g % p == 0:
                e = 0
                while n % p == 0:
                    n //= p
                    e += 1
                factors[p] = factors.get(p, 0) + e * mult
                g //= p  # g held p to the first power only
                if g == 1:
                    break
        if n == 1:
            return
    if n < 1018081:
        # Coprime to every prime <= 1000, and 1009^2 > n: n is prime.
        factors[n] = factors.get(n, 0) + mult
        return
    root = isqrt(n)
    if root * root == n:
        collect(root, mult * 2, factors)
        return
    cube_root = round(cbrt(n))
    if cube_root * cube_root * cube_root == n:
        collect(cube_root, mult * 3, factors)
        return
    if is_prime(n):
        factors[n] = factors.get(n, 0) + mult
        return
    d = pollard_brent(n)
    collect(d, mult, factors)
    collect(n // d, mult, factors)


def sigma(x):
    factors = {}
    collect(x, 1, factors)
    result = 1
    for p, e in factors.items():
        result *= (pow(p, e + 1) - 1) // (p - 1)
    return result


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    try:
        name = os.listdir(in_dir)[0]
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
    except OSError:
        name = None
        data = os.read(0, 1 << 20)
    nums = list(map(int, data.split()))
    answers = []
    cache = {}
    for x in nums[1:1 + nums[0]]:
        ans = cache.get(x)
        if ans is None:
            ans = sigma(x)
            cache[x] = ans
        answers.append(str(ans))
    out = ("\n".join(answers) + "\n").encode()
    if name is None:
        os.write(1, out)
    else:
        out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
        out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
        with open(os.path.join(out_dir, out_name), "wb") as fh:
            fh.write(out)


main()
