from os import environ, listdir, makedirs
from os.path import join
from math import gcd, isqrt

# Reviser note: the whole trick here is pushing work into C primitives.
# Python-level loops only orchestrate; every heavy operation (gcd, modular
# exponentiation, big multiplication inside the rho walk) runs in CPython's
# C core, so the per-number cost stays dominated by a handful of calls
# rather than by bytecode. Sorting the hard composites descending also
# matters: pairing two similarly-sized monsters keeps the shared modulus
# balanced, which shortens the expected walk before a collision shows up.

# Sieve the primes below 1000 and their product (the primorial). One gcd
# against the primorial tells us whether a number has any small factor at
# all, which is far cheaper than trial-dividing every number by 168 primes.
_sieve = bytearray(b"\x01") * 1000
PRIMES = []
PRIMORIAL = 1
for _i in range(2, 1000):
    if _sieve[_i]:
        PRIMES.append(_i)
        PRIMORIAL *= _i
        if _i * _i < 1000:
            _sieve[_i * _i :: _i] = b"\x00" * len(_sieve[_i * _i :: _i])
del _sieve, _i

# Deterministic Miller-Rabin base sets. The small sets are the published
# thresholds for strong pseudoprimes; the seven-base set decides every
# integer below 2**64, which covers the whole input range (< 2**62).
_MAGIC = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    if n < 2:
        return False
    if n < 1000000:
        for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
            if n % p == 0:
                return n == p
    if n < 2047:
        bases = (2,)
    elif n < 1373653:
        bases = (2, 3)
    elif n < 9080191:
        bases = (31, 73)
    elif n < 25326001:
        bases = (2, 3, 5)
    elif n < 3215031751:
        bases = (2, 3, 5, 7)
    elif n < 4759123141:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    else:
        bases = _MAGIC
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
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
    """Pollard's rho with Brent's cycle search and batched gcds."""
    c = 1
    while True:
        y = 2
        r = 1
        g = 1
        x = ys = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                q = 1
                m = 128 if r - k > 128 else r - k
                for _ in range(m):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            # Both factors landed in one batch: replay it step by step.
            g = 1
            for _ in range(256):
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
                if g > 1:
                    break
        if g != n:
            return g
        c += 2  # unlucky polynomial; try the next odd constant


def pair_rho(a, b):
    """Split two composites with one Brent walk modulo a * b.

    The walk reduces modulo each prime factor of a and of b, so a collision
    modulo any of those primes shows up in the batched gcd and splits that
    number. Two numbers therefore share one walk instead of paying for two.
    Returns {n: factor}; a factor of None means the walk collided modulo
    both factors of n at once and n needs its own rho run.
    """
    big = a * b
    y = 2
    r = 1
    found = {}
    while len(found) < 2 and r <= 1 << 21:
        x = y
        for _ in range(r):
            y = (y * y + 1) % big
        k = 0
        while k < r and len(found) < 2:
            q = 1
            m = 128 if r - k > 128 else r - k
            for _ in range(m):
                y = (y * y + 1) % big
                q = q * (x - y) % big
            g = gcd(q, big)
            if g > 1:
                for n in (a, b):
                    if n not in found:
                        d = gcd(g, n)
                        if 1 < d < n:
                            found[n] = d
                        elif d == n:
                            found[n] = None
            k += m
        r <<= 1
    return found


def perfect_root(n):
    """Return (root, exponent) if n is a perfect square or cube, else None.

    A float cube root is accurate to well under 1 at this size, so checking
    the neighbours of the rounded value is exact.
    """
    r = isqrt(n)
    if r * r == n:
        return r, 2
    r = round(n ** (1.0 / 3.0))
    for cand in (r - 1, r, r + 1):
        if cand > 1 and cand * cand * cand == n:
            return cand, 3
    return None


def factor_into(n, out):
    """Append the prime factors of n (all > 1000) to out, unsorted."""
    if n == 1:
        return
    root = perfect_root(n)
    if root is not None:
        sub = []
        factor_into(root[0], sub)
        out += sub * root[1]
        return
    if is_prime(n):
        out.append(n)
        return
    d = rho(n)
    factor_into(d, out)
    factor_into(n // d, out)


def strip_small(x):
    """Remove every prime factor below 1000; return (factors, remainder)."""
    fac = []
    rem = x
    g = gcd(rem, PRIMORIAL)
    if g > 1:
        for p in PRIMES:
            if g % p == 0:
                while rem % p == 0:
                    rem //= p
                    fac.append(p)
                g //= p
                if g == 1:
                    break
    return fac, rem


def finish(fac, rem, split):
    """Factor a hard remainder given one split of it (or None)."""
    if split is None:
        split = rho(rem)
    factor_into(split, fac)
    factor_into(rem // split, fac)
    fac.sort()
    return " ".join(map(str, fac))


def main():
    in_dir = environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = listdir(in_dir)[0]
    with open(join(in_dir, name), "rb") as fh:
        data = fh.read().split()
    count = int(data[0])
    values = [int(token) for token in data[1 : 1 + count]]
    cache = {}
    seen = set()
    hard = []  # (remainder, value, factors) needing a rho split
    for x in values:
        if x in seen:
            continue
        seen.add(x)
        fac, rem = strip_small(x)
        if rem == 1:
            pass
        elif rem < 1018081:
            fac.append(rem)  # too small for two factors above 1000: prime
        else:
            root = perfect_root(rem)
            if root is not None:
                sub = []
                factor_into(root[0], sub)
                fac += sub * root[1]
            elif is_prime(rem):
                fac.append(rem)
            else:
                hard.append((rem, x, fac))
                continue
        fac.sort()
        cache[x] = " ".join(map(str, fac))
    # Pair the hard remainders largest-first so neighbours need a similar
    # number of rho steps and share one walk modulo their product.
    hard.sort(key=lambda item: -item[0])
    i = 0
    while i < len(hard):
        if i + 1 < len(hard) and hard[i][0] != hard[i + 1][0]:
            splits = pair_rho(hard[i][0], hard[i + 1][0])
            for rem, x, fac in hard[i : i + 2]:
                cache[x] = finish(fac, rem, splits.get(rem))
            i += 2
        else:
            rem, x, fac = hard[i]
            cache[x] = finish(fac, rem, None)
            i += 1
    lines = [cache[x] for x in values]
    makedirs(out_dir, exist_ok=True)
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
