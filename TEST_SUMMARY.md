# TEST SUMMARY

- `wolframscript -file examples/alcoved-demo.wl`
  - Loads the package, computes the parametric weighted count for an axis-aligned smooth polytope, and validates the result against a brute-force enumeration.
  - Calls `ParametricWeightedIntegerPointCountAlgorithm` to print the Step 1–3 intermediate data described by Algorithm 1.
  - Evaluates the weighted Ehrhart polynomial at $t=3$ and compares it with the brute-force count.
  - Builds the weighted $h^*$-polynomial via `WeightedHStarPolynomial` and double-checks that its coefficients reproduce ${\text{ehr}}_{P,w}(t)$ through the binomial relation.
  - Calls `WeightedHStarDilateAnalysis` for scales $\{1,2,5\}$ to summarize coefficient sign patterns and root behaviour of $h^*_{rP,w}(z)$.
  - Uses `WeightedHStarPositivityRegion` on a symbolic weight to describe the cone of coefficients guaranteeing nonnegative weighted $h^*$ entries.
  - Computes $\dim L_{P,m}$ with `WeightedHStarImageSpace` and samples sign patterns via `WeightedHStarSignPatterns`.
