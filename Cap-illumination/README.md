# Illuminating unconditional cap bodies by a single plane rotation

Open [rotation.pdf](rotation.pdf) for the paper. The corresponding TeX source is included.

The plane in Theorem 1 is fixed by the dimension. The angle may depend on the axial tips of the body. The theorem treats both the finite convex-union model and the at-most-countable segment model. Its angle bound is sufficient.

## Finite rotation checks

Run `python -B verify.py`. Each row reports the dimension, a test threshold N, a witness (rotation sign, signed support) at that threshold and the number of successful exclusion tests. The first six planes are those of the theorem. Two additional planes test the computation.

For columns a and v spanning the plane, set A = av^T - va^T, B = AA^T and w = (a.a)(v.v) - (a.v)^2. The program chooses N as the maximum of (B_ii + |B_ij|)/|A_ij| over ordered distinct indices. It checks the orthogonality of Q = I + 2(nA - B)/(n^2 + w) exactly for n of either sign. At |n| = N it searches for a two-coordinate template that remains in the closed cube. At ratios |n|/N of 1.000001 and 2 it tests all signed supports of size at least two.

For each support s it finds an integer row e for which the terms (eQ)_j s_j have one weak sign and the absolute sum exceeds the sum of absolute entries of e. Increasing the nonzero coordinate magnitudes from one preserves the strict inequality. Thus Qz cannot lie in the cube. The 16,656 exclusions concern only those samples. No assertion of an optimal angle follows from this test.

Related problem: [Bezdek, Ivanov and Strachan, Conjecture 9](https://arxiv.org/pdf/2204.04561v1#page=4).

## Reproduction

Use Python 3.11 or later with assertions enabled. The scripts use only the standard library. Run commands from the extracted directory. For the PDFs use pdfLaTeX with the packages listed in each preamble. References are included in the sources.

```sh
pdflatex -halt-on-error -interaction=nonstopmode rotation.tex
pdflatex -halt-on-error -interaction=nonstopmode rotation.tex
```

Verify the distributed files before recompiling. The manifest covers every other file in this directory. On systems with GNU coreutils run `sha256sum -c SHA256SUMS`. Rebuilt PDFs may differ in metadata.

## Licenses

Paper text, TeX and PDF are licensed under [CC BY 4.0](LICENSES/CC-BY-4.0.txt). Computational material, including frozen inputs and certificates, is under [Apache-2.0](LICENSES/Apache-2.0.txt). See the [file-by-file license scope](LICENSE). Verify the unmodified files against SHA256SUMS before running the examples.
