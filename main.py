"""Divisor Sum Sprint: sigma(X) for up to 128 integers below 2^62.

Strategy, tuned for CPU time in pure Python 3.13 (standard library only):

1. Small factors (primes <= 1000) are found for all of a number at once with
   one C-implemented gcd against the primorial.  The gcd is squarefree, so
   its prime factors are exactly the distinct small primes dividing X, and
   scanning the prime list can stop as soon as the remaining gcd is 1 or is
   itself prime.  A prime or hard semiprime therefore pays one gcd instead
   of 168 trial divisions.
2. A leftover perfect square is split with math.isqrt (C speed) before any
   primality test, so squares of large primes never reach Pollard's rho.
3. Primality is deterministic Miller-Rabin: the first prime bases with
   their proven size thresholds for smaller leftovers, and the seven bases
   known to decide every integer below 2^64 for large ones.  pow() does
   the modular exponentiation in C.  This rejects the strong pseudoprimes
   and Carmichael numbers the hidden tests plant for weaker base sets.
4. Remaining composites are split with Pollard's rho in Brent's form,
   batching 256 steps per gcd and reducing the accumulated product only
   every 8 steps.  The inner loops are unrolled by 8.  If a polynomial
   x^2 + c closes its cycle without a factor (g == n even after
   backtracking the last batch), the next constant c is tried, so the
   planted x^2 + 1 failures are handled.
5. sigma is the product over prime powers p^e of (p^(e+1) - 1) / (p - 1),
   in exact Python integers (answers can exceed 2^64).  Results are cached
   per run because an input may repeat a value.

Input is the single file in MAKEFUN_INPUT_DIR (default /input); answers go
to the matching .out file in MAKEFUN_OUTPUT_DIR (default /output), one
exact decimal integer per line, in input order.  Everything is seeded /
deterministic: no randomness anywhere, so two runs write identical bytes.
"""

import os
from math import gcd, isqrt, prod

# Primes up to 1000 and their product (the primorial used for batch gcd).
PRIMES = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67,
    71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149,
    151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211, 223, 227, 229,
    233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283, 293, 307, 311, 313,
    317, 331, 337, 347, 349, 353, 359, 367, 373, 379, 383, 389, 397, 401, 409,
    419, 421, 431, 433, 439, 443, 449, 457, 461, 463, 467, 479, 487, 491, 499,
    503, 509, 521, 523, 541, 547, 557, 563, 569, 571, 577, 587, 593, 599, 601,
    607, 613, 617, 619, 631, 641, 643, 647, 653, 659, 661, 673, 677, 683,
    691, 701, 709, 719, 727, 733, 739, 743, 751, 757, 761, 769, 773, 787, 797,
    809, 811, 821, 823, 827, 829, 839, 853, 857, 859, 863, 877, 881, 883, 887,
    907, 911, 919, 929, 937, 941, 947, 953, 967, 971, 977, 983, 991, 997,
)
PRIMORIAL = prod(PRIMES)

_cache = {}


def is_prime(n):
    """Deterministic Miller-Rabin for n < 2^64 (n odd, n > 1000 here)."""
    if n < 341550071728321:
        # First prime bases, each tuple proven below the next threshold:
        # smallest strong pseudoprimes to the first k primes are
        # 2047, 1373653, 25326001, 3215031751, 2152302898747,
        # 3474749660383, 341550071728321 for k = 1..7.
        if n < 3215031751:
            if n < 25326001:
                bases = (2, 3, 5) if n >= 1373653 else (2, 3)
            else:
                bases = (2, 3, 5, 7)
        elif n < 2152302898747:
            bases = (2, 3, 5, 7, 11)
        elif n < 3474749660383:
            bases = (2, 3, 5, 7, 11, 13)
        else:
            bases = (2, 3, 5, 7, 11, 13, 17)
    else:
        # Seven bases known to decide every integer below 2^64.
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    d = n - 1
    s = 0
    while not d & 1:
        d >>= 1
        s += 1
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


def rho(n):
    """Return a nontrivial factor of composite n (no factor <= 1000)."""
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        x = ys = 2
        while g == 1:
            x = y
            # Advance y by r steps (no product accumulation here).
            i = r
            while i >= 8:
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                i -= 8
            while i:
                y = (y * y + c) % n
                i -= 1
            # Compare the next r values against the anchor x, batching
            # the differences into q; one gcd per 256 steps.
            k = 0
            while k < r and g == 1:
                ys = y
                i = r - k
                if i > 256:
                    i = 256
                while i >= 8:
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    q %= n
                    i -= 8
                while i:
                    y = (y * y + c) % n
                    q *= x - y
                    i -= 1
                q %= n
                g = gcd(q, n)
                k += 256
            r <<= 1
        if g < n:
            return g
        # g == n: either both factors landed in the last batch (backtrack
        # it step by step) or this polynomial's cycle closed with no
        # factor at all (then try the next constant).
        g = 1
        steps = 0
        while g == 1 and steps < 256:
            ys = (ys * ys + c) % n
            g = gcd(x - ys, n)
            steps += 1
        if 1 < g < n:
            return g
        c += 1


def add_factors(m, fac):
    """Add the prime factorisation of m (> 1, no factor <= 1000) to fac."""
    root = isqrt(m)
    if root * root == m:
        sub = {}
        add_factors(root, sub)
        for p, e in sub.items():
            fac[p] = fac.get(p, 0) + 2 * e
        return
    if is_prime(m):
        fac[m] = fac.get(m, 0) + 1
        return
    d = rho(m)
    add_factors(d, fac)
    add_factors(m // d, fac)


def sigma(n):
    """Sum of all positive divisors of n, exact."""
    cached = _cache.get(n)
    if cached is not None:
        return cached
    m = n
    result = 1
    g = gcd(m, PRIMORIAL)
    if g > 1:
        for p in PRIMES:
            if g == 1:
                break
            if p * p > g:
                p = g  # the remaining gcd is itself a prime factor
            elif g % p:
                continue
            g //= p
            m //= p
            if m % p:
                result *= p + 1
            else:
                e = 2
                m //= p
                while not m % p:
                    m //= p
                    e += 1
                result *= (p ** (e + 1) - 1) // (p - 1)
            if m == 1:
                break
    if m > 1:
        fac = {}
        add_factors(m, fac)
        for p, e in fac.items():
            if e == 1:
                result *= p + 1
            else:
                result *= (p ** (e + 1) - 1) // (p - 1)
    _cache[n] = result
    return result


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as handle:
        data = handle.read()
    numbers = list(map(int, data.split()))
    count = numbers[0]
    answers = [str(sigma(x)) for x in numbers[1:1 + count]]
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    out_path = os.path.join(out_dir, out_name)
    try:
        handle = open(out_path, "w")
    except FileNotFoundError:
        os.makedirs(out_dir, exist_ok=True)
        handle = open(out_path, "w")
    with handle:
        handle.write("\n".join(answers))
        handle.write("\n")


if __name__ == "__main__":
    main()
