"""Divisor Sum Sprint: sigma(X) for up to 128 integers below 2^62.

Method, in the order a number meets it:

1. Primorial-gcd strip: one gcd against the product of the primes up to
   1000 (reduced mod X first) finds every small prime factor at once,
   instead of a Python trial-division loop over 168 primes.
2. Perfect square / cube roots, so prime powers never reach rho.
3. Deterministic Miller-Rabin with the base set sized to the residual:
   {2, 7, 61} below 4,759,123,141, the first five primes below
   2,152,302,898,747, and Sinclair's seven bases above that (exact for
   every 64-bit integer, so strong pseudoprimes and Carmichael numbers
   are judged composite).
4. Pollard-Brent rho for the remaining composites, packed: several
   residuals share one walk on their product modulus (the iteration
   reduced mod each residual is exactly that residual's own walk), so
   the big-integer arithmetic in C advances all of them at once.
   Residuals are grouped by similar size with a 512-bit product budget.
   The gcd batch product is accumulated unreduced in groups of six
   steps, and when some components finish first the survivors continue
   from the transferred Brent state on their smaller product modulus
   instead of restarting.  A cycle that closes without a factor
   restarts that residual alone with the next polynomial constant.

Duplicate inputs are factored once.  Standard library only.

Measured locally (CPython 3.12) against a reference-shaped program
(trial division below 1000, Sinclair Miller-Rabin, plain Pollard-Brent
with a gcd every 128 steps): about 84 ms vs 116 ms on the 128-number
full public example and about 49 ms vs 111 ms on the 49-number
practice example.
"""

import os
from math import cbrt, gcd, isqrt, prod


def _primes_upto(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i::i] = b"\x00" * len(sieve[i * i::i])
    return tuple(i for i in range(limit + 1) if sieve[i])


PRIMES = _primes_upto(1000)
PRIMORIAL = prod(PRIMES)
BASES_SMALL = (2, 7, 61)
BASES_MID = (2, 3, 5, 7, 11)
BASES_BIG = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    """Deterministic Miller-Rabin for n < 2^64 (n > 1000, no small factor)."""
    if n < 4759123141:
        bases = BASES_SMALL
    elif n < 2152302898747:
        bases = BASES_MID
    else:
        bases = BASES_BIG
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in bases:
        if a >= n:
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


def _backtrack(n, x, ys, c):
    """Step one component alone until the gcd isolates its factor."""
    g = 1
    while g == 1:
        ys = (ys * ys + c) % n
        g = gcd(x - ys, n)
    return g


def brent_group(comps, c=1, state=None):
    """Brent rho on the product modulus of comps.

    Returns one factor per component, or the component itself when its
    cycle closes without a factor (the caller restarts it with c + 1).
    state=(x, y, r, k) resumes inside a checked phase; the batch
    product restarts at 1 because the finished block was already
    checked coprime for every survivor.
    """
    mod = prod(comps)
    if state is None:
        y = 2
        r = 1
    else:
        x, y, r, k = state
    while True:
        if state is None:
            # plain advance: snapshot x, move y r steps unchecked
            x = y
            done = 0
            while done + 8 <= r:
                y = (y * y + c) % mod
                y = (y * y + c) % mod
                y = (y * y + c) % mod
                y = (y * y + c) % mod
                y = (y * y + c) % mod
                y = (y * y + c) % mod
                y = (y * y + c) % mod
                y = (y * y + c) % mod
                done += 8
            while done < r:
                y = (y * y + c) % mod
                done += 1
            k = 0
        state = None
        # checked advance: another r steps, gcd of the difference
        # product every block of at most 96 steps
        while k < r:
            ys = y
            steps = r - k
            if steps > 96:
                steps = 96
            q = 1
            done = 0
            while done + 6 <= steps:
                y = (y * y + c) % mod; q *= x - y
                y = (y * y + c) % mod; q *= x - y
                y = (y * y + c) % mod; q *= x - y
                y = (y * y + c) % mod; q *= x - y
                y = (y * y + c) % mod; q *= x - y
                y = (y * y + c) % mod; q *= x - y
                q %= mod
                done += 6
            while done < steps:
                y = (y * y + c) % mod
                q *= x - y
                done += 1
            q %= mod
            k += steps
            g = gcd(q, mod)
            if g > 1:
                results = [None] * len(comps)
                survivors = []
                positions = []
                for i, n in enumerate(comps):
                    gi = gcd(g, n)
                    if gi == 1:
                        survivors.append(n)
                        positions.append(i)
                    elif gi == n:
                        results[i] = _backtrack(n, x % n, ys % n, c)
                    else:
                        results[i] = gi
                if survivors:
                    sub = prod(survivors)
                    sub_results = brent_group(
                        tuple(survivors), c, (x % sub, y % sub, r, k))
                    for pos, value in zip(positions, sub_results):
                        results[pos] = value
                return tuple(results)
        r *= 2


def solve_numbers(nums):
    """Return sigma(n) for each distinct n in nums."""
    factors = [dict() for _ in nums]
    work = []  # [index, composite residual, multiplicity, rho constant]

    def classify(idx, m, mult):
        """Strip/classify m; queue it for rho only if composite residual."""
        stack = [(m, mult)]
        fac = factors[idx]
        while stack:
            m, mult = stack.pop()
            if m == 1:
                continue
            if m <= 1000:
                for p in PRIMES:
                    if p * p > m:
                        break
                    while m % p == 0:
                        fac[p] = fac.get(p, 0) + mult
                        m //= p
                if m > 1:
                    fac[m] = fac.get(m, 0) + mult
                continue
            g = gcd(m, PRIMORIAL % m)
            if g > 1:
                for p in PRIMES:
                    if g == 1:
                        break
                    if g % p == 0:
                        e = 0
                        while m % p == 0:
                            m //= p
                            e += 1
                        fac[p] = fac.get(p, 0) + e * mult
                        while g % p == 0:
                            g //= p
                if m == 1:
                    continue
            r = isqrt(m)
            if r * r == m:
                stack.append((r, mult * 2))
                continue
            r = round(cbrt(m))
            for cand in (r - 1, r, r + 1):
                if cand > 1 and cand * cand * cand == m:
                    stack.append((cand, mult * 3))
                    break
            else:
                if is_prime(m):
                    fac[m] = fac.get(m, 0) + mult
                else:
                    work.append([idx, m, mult, 1])

    for idx, n in enumerate(nums):
        classify(idx, n, 1)

    while work:
        work.sort(key=lambda item: item[1].bit_length(), reverse=True)
        pending = work
        work = []
        # Restart items (constant > 1) run alone; fresh residuals pack
        # into groups of similar size under a 512-bit product budget.
        groups = [[item] for item in pending if item[3] != 1]
        group = []
        bits = 0
        for item in pending:
            if item[3] != 1:
                continue
            b = item[1].bit_length()
            if group and bits + b > 512:
                groups.append(group)
                group = []
                bits = 0
            group.append(item)
            bits += b
        if group:
            groups.append(group)
        for group in groups:
            if len(group) == 1:
                item = group[0]
                splits = ((item, brent_group((item[1],), item[3])[0]),)
            else:
                found = brent_group(tuple(item[1] for item in group))
                splits = tuple(zip(group, found))
            for item, g in splits:
                idx, m, mult, c = item
                if g == m:
                    work.append([idx, m, mult, c + 1])
                else:
                    classify(idx, g, mult)
                    classify(idx, m // g, mult)

    out = []
    for fac in factors:
        s = 1
        for p, e in fac.items():
            s *= (pow(p, e + 1) - 1) // (p - 1)
        out.append(s)
    return out


def main():
    name = os.listdir("/input")[0]
    with open(os.path.join("/input", name), "rb") as fh:
        data = fh.read().split()
    nums = list(map(int, data[1:]))
    distinct = list(dict.fromkeys(nums))
    sigmas = dict(zip(distinct, solve_numbers(distinct)))
    text = "\n".join(str(sigmas[n]) for n in nums) + "\n"
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join("/output", out_name), "w") as fh:
        fh.write(text)


if __name__ == "__main__":
    main()
