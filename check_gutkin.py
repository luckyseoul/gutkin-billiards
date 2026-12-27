"""Exact checks of the two examples in gutkin-billiards.tex (Python 3.9+).
Coefficients in ascending order. No root approximations or dependencies.
"""
from fractions import Fraction as Q
from math import gcd


def check(ok, message):
    if not ok:
        raise ArithmeticError(message)


def product(f, g):
    out = [0] * (len(f) + len(g) - 1)
    for i, u in enumerate(f):
        for j, v in enumerate(g):
            out[i+j] += u*v
    return out


def tan_multiple(k, t2):
    # Track tan(j*delta)/tan(delta) for t2 = tan(delta)^2.
    z = 0
    for _ in range(k):
        z = (z + 1) / (1 - z * t2)
    return z


def example(k, f, t2, expected):
    g = gcd(k-1, k+1)
    a, b = (k-1)//g, (k+1)//g
    poly = [-a, b] + [0]*(k-2) + [-b, a]
    simple = [-1, 3, -3, 1]
    if k % 2:
        simple = product(simple, [1, 1])
    check(poly == product(f, simple), "factorization")
    A, B, C = reversed(f)
    check(A == C and B*B < 4*A*C and gcd(A, B) == 1, "primitive irreducible")
    check(Q(-B, 2*A) == (1-t2)/(1+t2), "cos(2 delta)")
    check(tan_multiple(k, t2) == k, "angle equation")
    J = A*b*b+B*a*b+C*a*a
    check(J == expected and J % A**k == 0 and gcd(J//A**k, A) == 1, "valuation")
    print(f"PASS n={k}, tan^2(delta)={t2}, J={J}, exact divisor {A}^{k}")


if __name__ == "__main__":
    example(4, [3, 4, 3], Q(5), 162)
    example(5, [2, 1, 2], Q(5, 3), 32)
