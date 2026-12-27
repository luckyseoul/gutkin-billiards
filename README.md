# A single Fourier mode for a constant-angle billiard

Nicholas Perry · 26 December 2026 · Research draft for independent review

[Paper (PDF)](gutkin-billiards.pdf) · [LaTeX source](gutkin-billiards.tex) · [Verification script](check_gutkin.py)

For a fixed acute angle $\delta$, can two different integers $n>1$ satisfy $\tan(n\delta)=n\tan\delta$? The paper gives a proof of uniqueness by comparing one exceptional $p$-adic conjugate with the product over all conjugates. This addresses Gutkin’s equivalent Conjectures 1 and 2 on constant-angle billiards. The stronger general irreducibility question remains open.

## Verify the examples

The script verifies the two examples in Section 4. It checks the factorizations, exact angle identities and divisibility at the primes 3 and 2 for indices 4 and 5. The general argument is in the paper.

Run from the repository root with Python 3.9 or later. Only the standard library is needed.

```sh
python3 -I -B -O check_gutkin.py
```

## Build the paper

Use TeX Live with pdfLaTeX and the packages listed in the source. The figure is drawn with TikZ. Run twice to resolve cross-references.

```sh
pdflatex -interaction=nonstopmode -halt-on-error gutkin-billiards.tex
pdflatex -interaction=nonstopmode -halt-on-error gutkin-billiards.tex
```

The paper discloses AI assistance in mathematical development, drafting and verification.
