import os
from math import gcd, isqrt


def small_primes(limit=1000):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * ((limit - i * i) // i + 1)
    return [i for i in range(limit + 1) if sieve[i]]


PRIMES = small_primes()
PRIMORIAL = 1
for _p in PRIMES:
    PRIMORIAL *= _p

# Deterministic Miller-Rabin bases for every integer below 2**64.
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    r = 0
    while d % 2 == 0:
        d //= 2
        r += 1
    for a in BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(r - 1):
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
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        m = 256
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(m, r - k)):
                    y = (y * y + c) % n
                    q = q * abs(x - y) % n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
        if g != n:
            return g
        c += 1


def factor(n, out):
    if n == 1:
        return
    root = isqrt(n)
    if root * root == n:
        factor(root, out)
        factor(root, out)
        return
    if is_prime(n):
        out.append(n)
        return
    d = pollard(n)
    factor(d, out)
    factor(n // d, out)


def sigma(x):
    factors = []
    n = x
    g = gcd(n, PRIMORIAL)
    if g > 1:
        for p in PRIMES:
            if p * p > n:
                break
            if g % p == 0:
                while n % p == 0:
                    n //= p
                    factors.append(p)
                if n == 1:
                    break
    if n > 1:
        factor(n, factors)
    factors.sort()
    total = 1
    i = 0
    while i < len(factors):
        p = factors[i]
        term = 1
        power = 1
        while i < len(factors) and factors[i] == p:
            power *= p
            term += power
            i += 1
        total *= term
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    try:
        names = [name for name in os.listdir(in_dir) if name.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = sorted(names)[0]
        with open(os.path.join(in_dir, name), "rb") as handle:
            data = handle.read().split()
    else:
        import sys

        data = sys.stdin.buffer.read().split()
    if not data:
        return
    count = int(data[0])
    values = [int(token) for token in data[1 : 1 + count]]
    cache = {}
    lines = []
    for value in values:
        answer = cache.get(value)
        if answer is None:
            answer = sigma(value)
            cache[value] = answer
        lines.append(str(answer))
    text = "\n".join(lines) + "\n"
    if names:
        os.makedirs(out_dir, exist_ok=True)
        out_name = name[:-3] + ".out"
        with open(os.path.join(out_dir, out_name), "w") as handle:
            handle.write(text)
    else:
        import sys

        sys.stdout.write(text)


if __name__ == "__main__":
    main()
