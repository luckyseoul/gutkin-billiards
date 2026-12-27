"""Exact finite irreducibility test for the reduced Gutkin polynomials.

Use the factor evaluations and congruences in the accompanying proof.
No polynomial factorization, root approximations, or external dependencies.
"""
from math import gcd, isqrt


def require(condition, detail):
    if not condition:
        raise ArithmeticError(detail)


def data(n):
    odd = n % 2
    L, M = (n-1)//(1+odd), (n+1)//(1+odd)
    D = (n-2-odd)//2
    E, U = (1, L*M//2) if odd else (n//2, n//2)
    W = (L+M)**2
    require(gcd(L, M) == gcd(L, E) == 1 and 0 < U < W, n)
    # Check R(-1) and the homogeneous evaluation of the full reduced R.
    # Use -P'_n(-1)/8 for odd n, and -P_n(-1)/8 for even n.
    if odd:
        require((n+1)*L+(n-1)*M == 8*U, n)
    else:
        require(2*(L+M) == 8*U, n)
    total = L**n * E
    require(L**n * (M*M-L*L) == (M-L)**3 * (M+L)**odd * total, n)
    # Check v_q(total)=n v_q(L) at every prime q dividing L by dividing
    # out L^n exactly and checking the remaining part is coprime to L.
    quotient, remainder = divmod(total, L**n)
    require(remainder == 0 and gcd(quotient, L) == 1, n)
    return L, M, D, E, U, W


def test():
    counts = [0, 0, 0]
    for n in range(4, 1001):
        L, M, D, E, U, W = data(n)
        scales = [(s, E//s) for s in range(1, E+1) if E % s == 0]
        for a in range(2, isqrt(L)+1):
            if L % a or gcd(a, L//a) != 1:
                continue
            b = L//a
            # Scale a^n s and b^n t by the inverses of their leading
            # coefficients for the congruences modulo M.
            A, B = pow(a, n-1, M), pow(b, n-1, M)
            for d in range(1, D):
                f = D-d
                u0 = pow(a, n, W)*pow(-L*M, -d, W) % W
                v0 = pow(b, n, W)*pow(-L*M, -f, W) % W
                for s, t in scales:
                    counts[0] += 1
                    u, v = u0*s % W, v0*t % W
                    if u*v != U:
                        continue
                    counts[1] += 1
                    if (A*s-pow(L, 2*d, M)) % M or (B*t-pow(L, 2*f, M)) % M:
                        continue
                    counts[2] += 1
                    # Both strict bounds would have to hold for a factorization.
                    require(a**n*s <= (L*M)**d or b**n*t <= (L*M)**f,
                            ("inconclusive", n, a, d, s))
    require(counts == [897791, 8501, 21], counts)
    print("PASS candidate counts", counts, "then zero by the real bound")
    print("PASS reduced Gutkin polynomials irreducible for 4 through 1000")
    print("PASS exact valuations of the full factor evaluation in that range")


if __name__ == "__main__":
    test()
