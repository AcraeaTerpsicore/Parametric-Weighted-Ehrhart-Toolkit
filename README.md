# Parametric Weighted Ehrhart Toolkit

This repository contains a Wolfram Language implementation of the algorithm sketched in [*Computing parametric weighted Ehrhart polynomials of smooth polytopes*](https://arxiv.org/abs/2511.09744). The central entry point is `src/WeightedEhrhart.wl`, which exposes helpers for

- triangulating a smooth lattice polytope defined by inequalities of the form `A . x <= b`,
- integrating a homogeneous weight over each simplex via the Khovanskiǐ–Pukhlikov / Euler–Maclaurin style formula, and
- applying the multivariate Todd operator to obtain a closed polynomial that evaluates weighted integer point counts or (after substituting `b -> t b`) weighted Ehrhart polynomials.

## Requirements

- Wolfram Language 14 (or the associated `wolframscript` CLI).
- The `src` directory must be on the `$Path` (the provided scripts handle this automatically).

## Repository layout

```
├── README.md                   – this guide
├── FORMULAS.md                 – Todd, simplex integration, and KP relations used in the code
├── TEST_SUMMARY.md             – commands that were run to sanity-check the build
├── src/WeightedEhrhart.wl      – Wolfram Language package with exported functions
└── examples/alcoved-demo.wl    – end-to-end script that reproduces the sample run from the README
```

## Using the package

1. Load the package (either inside a notebook or via `wolframscript`).
   ```wl
   Get["src/WeightedEhrhart.wl"];
   ```
2. Build a parametric count:
   ```wl
   A = {{1, 0}, {-1, 0}, {0, 1}, {0, -1}};
   b0 = {2, 0, 3, 0};
   weight = Function[{x1, x2}, x1*x2];
   result = ParametricWeightedIntegerPointCount[A, b0, weight];
   ```
   The association stored in `result` has keys `"Polynomial"` (the symbolic formula), `"Vertices"`/`"Simplices"` (triangulation data), and the `"PerturbationSymbols"` used by the Todd operator.
3. Evaluate at a specific right-hand side `b`:
   ```wl
   EvaluateParametricCount[result, {2, 0, 3, 0}]
   ```
4. Request the weighted Ehrhart polynomial in the dilation parameter `t`:
   ```wl
   ehrhart = WeightedEhrhartPolynomial[result];
   ehrhart["Polynomial"] /. ehrhart["ScaleSymbol"] -> 3 /. Thread[result["ParameterSymbols"] -> {2, 0, 3, 0}]
   ```
5. Extract the weighted $h^*$-polynomial (numerator of the weighted Ehrhart series):
   ```wl
   hstar = WeightedHStarPolynomial[ehrhart];
   hstar["Polynomial"]
   ```
   The coefficients of `hstar["Polynomial"]` can be paired with binomial coefficients $\binom{t + d + m - i}{d + m}$ to reconstruct $\ehr_{P,w}(t)$.
6. For a fully scripted demo (including brute-force validations of both the weighted Ehrhart and weighted $h^*$ polynomials) run:
   ```bash
   wolframscript -file examples/alcoved-demo.wl
   ```

## Notes and limitations

- The implementation assumes the polytope is smooth (facet normals meeting at each vertex form a unimodular basis) so that the Todd/Euler–Maclaurin machinery applies.
- Triangulation is currently obtained by perturbing the vertex coordinates slightly and invoking `DelaunayMesh`. This works well for the low-dimensional smooth cases discussed in the reference article, but large or highly degenerate examples may require a tailored triangulation.
- The package works entirely in symbolic arithmetic; no numerical integration is required, but complex expressions can grow quickly as the input dimension or weight degree increases.

## Future extensions

- **Dedicated alcoved-polytope pipeline (Status: Not started).** Section 3 of the reference paper develops specialised combinatorial data structures for type-$A$ alcoved polytopes (metric cones, refinement to maximal alcoved fans, etc.). Extending the package with constructors that ingest $(b_{ij})$-data directly and exploit the fixed $\binom{2d}{d}$ vertex structure would streamline the workflow for the catalog computations listed there.
- **Weighted $h^*$ analyses (Status: In progress).** The new `WeightedHStarPolynomial` helper now constructs the numerator $h_{P,w}^*(z)$ from any parametric count, making it easy to study the sign patterns described in Sections 5–6. Future work could layer positivity-region exploration or automatic sampling over type cones on top of this foundation.
- **Large-dilate behaviour (Status: Not started).** Theorem 4.5 discusses root convergence for $h^*_{rP,w}$ as $r \to \infty$. Automating the computation of $h^{\langle r\rangle}(z)$, locating its roots numerically, and testing when all coefficients share a sign would provide an executable companion to the asymptotic statements.
