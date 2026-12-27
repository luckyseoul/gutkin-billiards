"""Check all 8,001 pairs of reduced polynomials for indices 2 through 128.

Each gcd is computed modulo a prime exceeding every leading coefficient.
A rational common factor would retain its positive degree after reduction.
Python 3.9+, standard library. A modular collision alone is inconclusive.
"""
from collections import Counter
from itertools import combinations
from math import gcd, isqrt


def require(condition, reason):
    if not condition:
        raise ArithmeticError(reason)


def is_prime(p):
    return p >= 2 and all(p % f for f in range(2, isqrt(p) + 1))


def trim(a):
    while a and not a[-1]:
        a.pop()
    return a


def gcd_mod(a, b, p):
    a = trim([v % p for v in a])
    b = trim([v % p for v in b])
    while b:
        inv = pow(b[-1], -1, p)
        while len(a) >= len(b):
            t = a[-1] * inv % p
            offset = len(a)-len(b)
            for i, v in enumerate(b):
                a[offset+i] = (a[offset+i] - t*v) % p
            trim(a)
        a, b = b, a
    inv = pow(a[-1], -1, p)
    return [v*inv % p for v in a]


def strip(poly, root):
    # Exact division by X-root over the integers.
    b = poly[:]
    for j in range(len(b)-1, 0, -1):
        b[j-1] += root * b[j]
    require(b[0] == 0, 'nonzero remainder')
    return b[1:]


def billiards():
    primes = (257, 263, 269, 271)
    require(all(is_prime(p) for p in primes), 'bad prime')
    polys = {}
    for k in range(2, 129):
        g = gcd(k-1, k+1)
        a, b = (k-1)//g, (k+1)//g
        f = [-a, b] + [0]*(k-2) + [-b, a]
        for x in [1]*3 + [-1]*(k % 2):
            f = strip(f, x)
        require(sum(f) and sum(v*(-1)**j for j,v in enumerate(f)), k)
        require(f[-1] == a < min(primes), k)
        polys[k] = f
    counts = Counter()
    for n, m in combinations(polys, 2):
        for p in primes:
            if gcd_mod(polys[n], polys[m], p) == [1]:
                counts[p] += 1
                break
        else:
            raise ArithmeticError(('inconclusive pair', n, m))
    require(sum(counts.values()) == 8001, counts)
    print('PASS Gutkin 8001 pairs through index 128, certificates by prime', dict(counts))


if __name__ == "__main__":
    billiards()
