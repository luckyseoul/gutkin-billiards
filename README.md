# A single Fourier mode for a constant-angle billiard

Nicholas Perry · 26 December 2026 · Research draft for independent review

[Paper (PDF)](gutkin-billiards.pdf) · [LaTeX source](gutkin-billiards.tex) · [Verification script](check_gutkin.py)

For a fixed acute angle $\delta$, can two different integers $n>1$ satisfy $\tan(n\delta)=n\tan\delta$? The paper gives a proof of uniqueness by comparing one exceptional $p$-adic conjugate with the product over all conjugates. This addresses Gutkin’s equivalent Conjectures 1 and 2 on constant-angle billiards. [Wei Xie’s earlier preprint](https://doi.org/10.5281/zenodo.24432644) states the general irreducibility theorem (Theorem 2.2), disjointness (Corollary 8.7) and the classification (Corollary 8.9). Lemma 2.3 includes a stronger version of the factor evaluation used here. The direct comparison of two indices in Section 3 avoids the general irreducibility theorem. We make no priority claim for disjointness or the classification.

Gutkin explicitly excludes +1 and −1 in the convention after Corollary 6 of [his preprint](https://arxiv.org/pdf/1012.2448#page=24). The gcd formula at the end of Section 3 retains these trivial factors.

The [unified manuscript](https://github.com/luckyseoul/finite-orbits/blob/main/finite-orbits.pdf#page=8) collects all four papers. This result appears in §3.

## Verify the examples

The script verifies the two examples in Section 4. It checks the factorizations, exact angle identities and divisibility at the primes 3 and 2 for indices 4 and 5. The general argument is in the paper.

Run from the repository root with Python 3.9 or later. Only the standard library is needed.

```sh
python3 -I -B -O check_gutkin.py
```

## Extended finite checks

The Python pair check tests all 8,001 pairs through index 128 by reducing modulo 257 and 263. The factor check verifies Section 5 by eliminating every proper factorization for indices 4–1000. It also checks the valuation formula for the full reduced polynomial. The product test uses C++17 and checks disjointness directly for all 498,501 pairs of indices from 2 through 1000.

```sh
python3 -I -B -O check_gutkin_pairs.py
python3 -I -B -O check_factors.py
c++ -std=c++17 -O3 check_gutkin_1000.cpp -o check_gutkin_1000
./check_gutkin_1000
```

For each smaller index, the C++ test takes the gcd of its reduced polynomial with the product of all later polynomials modulo 2147483647. Reducing the product modulo the smaller original polynomial preserves the gcd. Every rational common factor would retain its degree because the prime exceeds all the leading coefficients. The program verifies primality by trial division. None of the finite tests is needed for the all-index disjointness proof.

## Build the paper

Use TeX Live with pdfLaTeX and the packages listed in the source. The figure is drawn with TikZ. Run twice to resolve cross-references.

```sh
pdflatex -interaction=nonstopmode -halt-on-error gutkin-billiards.tex
pdflatex -interaction=nonstopmode -halt-on-error gutkin-billiards.tex
```

The paper discloses AI assistance in mathematical development, drafting and verification.
