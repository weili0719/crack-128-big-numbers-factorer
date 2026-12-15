"""Factor up to 128 integers below 2^62, as fast as pure Python allows.

Pipeline per number:
  1. Strip factors of two with bit tricks.
  2. One gcd against a primorial (product of the odd primes up to 997)
     reveals every small prime factor at once; only the primes that
     actually divide the gcd are then divided out.
  3. A perfect-square check (C-implemented isqrt) splits prime squares
     instantly instead of leaving them to rho, and a float cube root
     with exact neighbour checks does the same for prime cubes.
  4. Deterministic Miller-Rabin for < 2^64 (Sinclair's seven bases;
     {2, 7, 61} below 2^32) decides primality.  Composites almost
     always fall to the first base, so the full set is paid only for
     genuine primes.
  5. Pollard's rho with Brent's cycle search and batched gcd splits
     what is left.  The batch product is reduced modulo n each step
     (measured faster than letting it grow and letting gcd reduce it),
     and the inner loops are unrolled eightfold.

Reads the single file in /input and writes the matching file in
/output; with no /input file it reads stdin and writes stdout, which
is how the public sample checker drives it.
"""

import os
from math import gcd, isqrt


def _small_primes(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(limit ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i::i] = b"\x00" * len(sieve[i * i::i])
    return [i for i in range(3, limit + 1, 2) if sieve[i]]


_SMALL = _small_primes(997)
_PRIMORIAL = 1
for _p in _SMALL:
    _PRIMORIAL *= _p


def _is_prime(n):
    """Deterministic Miller-Rabin for n < 2^64; n odd, n > 2."""
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    if n < 4759123141:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    for a in bases:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _brent(n):
    """Return a nontrivial factor of composite n via Pollard-Brent."""
    c = 1
    while True:
        y = 2
        r = 1
        g = 1
        m = 64
        while g == 1:
            x = y
            # Advance y by r steps (no gcd work in this phase).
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
            k = 0
            while k < r and g == 1:
                ys = y
                q = 1
                take = r - k
                if take > m:
                    take = m
                i = take
                while i >= 8:
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    i -= 8
                while i:
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    i -= 1
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            # The batch collided modulo both factors; replay it slowly.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
            if g == n:
                c += 1
                continue
        return g


def _split(n, out):
    """Append the prime factors of n (odd, coprime to small primes)."""
    if n == 1:
        return
    r = isqrt(n)
    if r * r == n:
        _split(r, out)
        _split(r, out)
        return
    if _is_prime(n):
        out.append(n)
        return
    # A prime cube would cost rho about sqrt(p) steps; a float cube
    # root plus exact checks of its neighbours finds it at once.
    # (Fourth and higher powers are squares, or have a small base
    # that the primorial gcd already stripped.)
    r = round(n ** (1.0 / 3.0))
    for cand in (r - 1, r, r + 1):
        if cand > 1 and cand * cand * cand == n:
            _split(cand, out)
            _split(cand, out)
            _split(cand, out)
            return
    d = _brent(n)
    _split(d, out)
    _split(n // d, out)


def _factor(x):
    if x < 2:
        return []
    out = []
    # Factors of two.
    low = x & -x
    if low > 1:
        out.extend([2] * (low.bit_length() - 1))
        x //= low
        if x == 1:
            return out
    # Small odd primes, found with a single gcd.
    g = gcd(x, _PRIMORIAL)
    if g > 1:
        for p in _SMALL:
            if g % p == 0:
                while x % p == 0:
                    out.append(p)
                    x //= p
                if x == 1:
                    return out
                g //= p
                while g % p == 0:
                    g //= p
                if g == 1:
                    break
    _split(x, out)
    out.sort()
    return out


def main():
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as fh:
            data = fh.read()
    else:
        import sys
        data = sys.stdin.buffer.read()
    nums = list(map(int, data.split()))
    if not nums:
        return
    count = nums[0]
    lines = []
    cache = {}
    for x in nums[1:1 + count]:
        line = cache.get(x)
        if line is None:
            line = " ".join(map(str, _factor(x)))
            cache[x] = line
        lines.append(line)
    text = "\n".join(lines) + "\n"
    if names:
        out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
        os.makedirs("/output", exist_ok=True)
        with open("/output/" + out_name, "w") as fh:
            fh.write(text)
    else:
        import sys
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
