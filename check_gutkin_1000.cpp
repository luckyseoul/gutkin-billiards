// Independent, exact check of pairwise disjointness after removing the
// trivial roots, for indices 2 through 1000. No test of irreducibility.
// Build with g++ -O3 -std=c++17 check_gutkin_1000.cpp -o check_gutkin_1000
// If an irreducible factor other than X +/- 1 were common over Q, its
// primitive integral representative would divide both polynomials in Z[X].
// Its leading coefficient divides a_n, hence is nonzero modulo p. It would
// survive in the gcd of reduced P_n with the product of all later P_m.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>

using F = std::uint64_t;
using Poly = std::vector<F>;  // ascending powers, empty if zero
constexpr F p = 2147483647;   // all products below are smaller than 2^63
constexpr int N = 1000;

F inverse(F x) {
    if (!x) throw std::logic_error("zero denominator");
    F t = 1;
    for (F e = p - 2; e; e >>= 1) {
        if (e & 1) t = t*x % p;
        x = x*x % p;
    }
    return t;
}

void trim(Poly& f) {
    while (!f.empty() && !f.back()) f.pop_back();
}

bool coprime(Poly f, Poly g) {
    trim(g);
    while (!g.empty()) {
        F inv = inverse(g.back());
        while (f.size() >= g.size()) {
            F t = f.back()*inv % p;
            auto d = f.size() - g.size();
            for (std::size_t i = 0; i < g.size(); ++i)
                f[d+i] = (f[d+i] + p - t*g[i] % p) % p;
            trim(f);
        }
        f.swap(g);
    }
    return f.size() == 1;
}

// Synthetic division by X-r. The three factors X-1 and the factor X+1
// for odd indices are removed only from the smaller-index polynomial.
void strip(Poly& f, F r) {
    for (std::size_t i = f.size()-1; i; --i)
        f[i-1] = (f[i-1] + r*f[i]) % p;
    if (f.front()) throw std::logic_error("unexpected remainder");
    f.erase(f.begin());
}

F a(int n) { return (n-1)/std::gcd(n-1, n+1); }
F b(int n) { return (n+1)/std::gcd(n-1, n+1); }

bool check(int n) {
    if (n < 2 || n >= N) throw std::logic_error("invalid index");
    // P_n = a_n X^(n+1) - b_n X^n + b_n X - a_n.
    Poly reduced(n+2);
    reduced[0] = p-a(n); reduced[1] = b(n);
    reduced[n] = p-b(n); reduced[n+1] = a(n);
    for (int i = 0; i < 3; ++i) strip(reduced, 1);
    if (n % 2) strip(reduced, p-1);

    // Maintain R = product_{n<k<=m} P_k mod P_n. As reduced divides
    // P_n, reducing mod P_n also preserves the residue mod reduced.
    F c = b(n)*inverse(a(n)) % p;
    Poly R(n+1), S(2*N+2);
    R[0] = 1;
    for (int m = n+1; m <= N; ++m) {
        const F A = a(m), B = b(m);
        std::fill(S.begin(), S.begin()+n+m+2, 0);
        for (int i = 0; i <= n; ++i) {
            F u = A*R[i] % p, v = B*R[i] % p;
            S[i] += p-u;
            S[i+1] += v;
            S[i+m] += p-v;
            S[i+m+1] += u;
        }
        // Each S entry receives at most four contributions in the product
        // and three in the reduction, each at most p. All multiplications
        // of residues use reduced factors and fit into 64 bits.
        // X^(n+1) = c X^n - c X + 1 mod P_n.
        for (int i = m; i >= 0; --i) {
            F t = S[i+n+1] % p, s = t*c % p;
            S[i+n] += s;
            S[i+1] += p-s;
            S[i] += t;
        }
        for (int i = 0; i <= n; ++i) R[i] = S[i] % p;
    }
    return coprime(reduced, R);
}

int main() {
    for (F d = 2; d*d <= p; ++d)
        if (p % d == 0) throw std::logic_error("modulus is composite");
    static_assert(N < p, "degree loss possible");
    int pairs = 0;
    for (int n = 2; n < N; ++n) {
        if (!check(n)) {
            std::cerr << "Inconclusive at n=" << n << " modulo " << p << '\n';
            return 1;
        }
        pairs += N-n;
    }
    std::cout << "PASS Gutkin indices 2 through " << N << ", " << pairs
              << " pairs certified modulo " << p << '\n';
}
