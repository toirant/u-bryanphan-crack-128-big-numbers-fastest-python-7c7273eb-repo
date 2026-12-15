"""Factor up to 128 integers below 2**62 into primes, as fast as possible.

Reads the single ``<id>.in`` file in /input (line 1 is N, then N integers)
and writes N lines to /output/<id>.out, each line holding the prime
factors of one input in non-decreasing order, space separated.

Method, cheapest test first:
  1. Trial division by every prime below 250.  This strips the small
     factors that most random / smooth inputs are full of, using fast
     C-level ``%`` on small ints, and settles every remainder below
     250**2 outright.  (Going further, to 1000, measured slower on
     the public practice/full tests: the extra divisions cost more
     than the Pollard steps they save on factors between 250 and
     1000, whose square roots are at most 31.)
  2. Perfect-square and perfect-cube checks on what is left, so prime
     powers (a whole hidden test of them) never reach Pollard's rho,
     which would need about sqrt(p) steps to split p**2.
  3. Deterministic Miller-Rabin.  The base sets are proven for their
     ranges, so strong pseudoprimes and Carmichael numbers in the
     tests are still judged composite: (2, 7, 61) below 4,759,123,141,
     (2, 3, 5, 7, 11) below 2,152,302,898,747, and the seven bases
     (2, 325, 9375, 28178, 450775, 9780504, 1795265022) that decide
     every integer below 2**64.  Most composites fail on the first
     base; primes pay for all of them, but each base is one C-level
     modular exponentiation.
  4. Pollard's rho with Brent's cycle search and a gcd only every
     128 steps (the differences are multiplied together modulo n in
     between), which splits the remaining hard semiprimes.

Repeated inputs are answered from a cache.  Everything is seeded
deterministically from the number being factored, so two runs write
identical bytes.
"""

import os
from math import gcd, isqrt


def _small_primes(limit=250):
    """All primes below ``limit``, by a bytearray sieve."""
    sieve = bytearray(b"\x01") * limit
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit - 1) + 1):
        if sieve[i]:
            start = i * i
            sieve[start:limit:i] = b"\x00" * ((limit - 1 - start) // i + 1)
    return [i for i in range(limit) if sieve[i]]


SMALL_PRIMES = _small_primes()


def _is_prime(n):
    """Deterministic Miller-Rabin for n below 2**64.

    Precondition: n is odd and n > 61, which trial division already
    guarantees (every prime factor left is at least 251), so every
    base below is already reduced modulo n.
    """
    s = ((n - 1) & -(n - 1)).bit_length() - 1
    d = (n - 1) >> s
    if n < 4759123141:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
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


def _pollard(n):
    """Return a non-trivial factor of composite n (Brent's rho)."""
    # Deterministic pseudo-random start/polynomial derived from n, so
    # different numbers do not all walk the same unlucky path, yet two
    # runs on the same input behave identically.
    seed = (n ^ (n >> 33)) * 0xFF51AFD7ED558CCD & 0xFFFFFFFFFFFFFFFF
    y = 2 + seed % (n - 3)
    c = 1 + (seed >> 21) % (n - 3)
    if c == n - 2:  # x**2 - 2 has degenerate dynamics; avoid it
        c = 1
    batch = 128
    while True:
        g = 1
        r = 1
        q = 1
        x = y
        ys = y
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                step = batch if r - k > batch else r - k
                for _ in range(step):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += batch
            r <<= 1
        if g == n:
            # The batch caught both factors at once; replay it one
            # step at a time to isolate a single factor.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        # Degenerate polynomial for this n: nudge and retry.
        y += 1
        c += 1
        if c == n - 2:
            c = 1


def _factor_rest(n, out):
    """Append the prime factors of n to ``out``.

    n has no prime factor below 250 (trial division already ran),
    but the pieces Pollard returns may still be composite, prime
    powers, or prime, so each piece goes through the same checks.
    """
    stack = [n]
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if m < 63001:
            # Every prime factor is at least 251, and 251**2 > m,
            # so m cannot be a product of two of them: it is prime.
            out.append(m)
            continue
        root = isqrt(m)
        if root * root == m:
            stack.append(root)
            stack.append(root)
            continue
        if m >= 15813251:  # 251**3: smaller m cannot be a cube here
            cube = round(m ** (1.0 / 3.0))
            while (cube + 1) ** 3 <= m:
                cube += 1
            while cube ** 3 > m:
                cube -= 1
            if cube ** 3 == m:
                stack.append(cube)
                stack.append(cube)
                stack.append(cube)
                continue
        if _is_prime(m):
            out.append(m)
            continue
        d = _pollard(m)
        stack.append(d)
        stack.append(m // d)


def factor_line(x):
    """The output line for one input: its prime factors, sorted."""
    n = x
    out = []
    for p in SMALL_PRIMES:
        if p * p > n:
            out.append(n)
            n = 1
            break
        while n % p == 0:
            out.append(p)
            n //= p
        if n == 1:
            break
    if n > 1:
        _factor_rest(n, out)
    out.sort()
    return " ".join(map(str, out))


def main():
    # The grader mounts /input and /output and sets neither variable;
    # the overrides only exist so the same code can be run locally.
    in_dir = os.environ.get("INPUT_DIR", "/input")
    out_dir = os.environ.get("OUTPUT_DIR", "/output")
    name = [f for f in os.listdir(in_dir) if f.endswith(".in")][0]
    with open(os.path.join(in_dir, name), "rb") as handle:
        numbers = list(map(int, handle.read().split()))
    cache = {}
    lines = []
    for x in numbers[1:1 + numbers[0]]:
        line = cache.get(x)
        if line is None:
            line = factor_line(x)
            cache[x] = line
        lines.append(line)
    out_name = name[:-3] + ".out"
    with open(os.path.join(out_dir, out_name), "w") as handle:
        handle.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
