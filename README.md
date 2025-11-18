# Parametric Weighted Ehrhart Toolkit

This repository contains a Wolfram Language implementation of the algorithm sketched in *Computing parametric weighted Ehrhart polynomials of smooth polytopes*. The central entry point is `src/WeightedEhrhart.wl`, which exposes helpers for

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
5. For a fully scripted demo (including a brute-force validation of the output) run:
   ```bash
   wolframscript -file examples/alcoved-demo.wl
   ```

## Notes and limitations

- The implementation assumes the polytope is smooth (facet normals meeting at each vertex form a unimodular basis) so that the Todd/Euler–Maclaurin machinery applies.
- Triangulation is currently obtained by perturbing the vertex coordinates slightly and invoking `DelaunayMesh`. This works well for the low-dimensional smooth cases discussed in the reference article, but large or highly degenerate examples may require a tailored triangulation.
- The package works entirely in symbolic arithmetic; no numerical integration is required, but complex expressions can grow quickly as the input dimension or weight degree increases.
