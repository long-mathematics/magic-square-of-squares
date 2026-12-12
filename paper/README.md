# Exceptional equations and effective enumeration for magic squares of squares

Christopher D. Long · 12 December 2026 · [PDF](exceptional-equations.pdf) · [Source](main.tex) · [Research note](../notes/effective-enumeration.md) · [Audit](../audits/exceptional-equations.md)

Published as a [Hexagon preprint](https://hexagonmath.org/2612.01455v1) on 12 December 2026. The [deposited source](https://hexagonmath.org/src/2612.01455v1) matches [main.tex](main.tex) byte for byte. The PDF here is the locally compiled manuscript.

Theorem 1.1 gives the least degree of a nonzero relation on the rational root surface in terms of an invariant ideal. Theorem 1.2 is conditional on the prescribed-constant effective Vojta inequality and the classification of low-genus curves. It covers distinct grids with nonzero center over a specified number field. Neither theorem decides whether a distinct rational grid exists.

From the repository root, build with TeX Live and latexmk.

```sh
mkdir -p build
latexmk -pdf -interaction=nonstopmode -halt-on-error -outdir=build paper/main.tex
```

This manuscript is distributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The license statement here applies to the paper. The text was primarily AI-generated using OpenAI Codex under the author's direction. The author reports partial human understanding covering the statements and results.
